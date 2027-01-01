"""One fast-forward of a dedicated branch. No Contents or Git Data REST writes."""
import base64
import hashlib
import json
import os
import re
import subprocess
import urllib.error
import urllib.request

REPOS = {"IgorSabirov/vm-lab", "IgorSabirov/ToV"}
REF = "refs/heads/work-register"
NAMES = frozenset({"README.md","WORKS.json","WORKS.csv","COVERAGE.md","SOURCES.json"})
MARKER = ".work-register"
MAX_BLOB = 100_000_000


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def blob_id(data):
    h = hashlib.sha1(b"blob " + str(len(data)).encode() + b"\0")
    h.update(data)
    return h.hexdigest()


def marker(repo):
    return f"work-register v1 {repo}\n".encode()


def response(req):
    try:
        with urllib.request.urlopen(req,timeout=90) as result:
            return json.load(result)
    except urllib.error.HTTPError as e:
        with e:
            remaining=e.headers.get('x-ratelimit-remaining')
            reset=e.headers.get('x-ratelimit-reset')
            raise RuntimeError(f'PR metadata HTTP {e.code}, remaining={remaining}, reset={reset}') from e


def batches(repo):
    """Page the PR connection, including drafts and closed PRs. No diff or bodies."""
    check(repo in REPOS,'Unknown repository')
    token=os.environ.get('GITHUB_TOKEN')
    if not token:
        page=1
        while True:
            rows=response(urllib.request.Request(
                f'https://api.github.com/repos/{repo}/pulls?state=all&sort=created&direction=asc'
                f'&per_page=100&page={page}',headers={'User-Agent':'work-register'}))
            yield rows
            if len(rows)<100:
                return
            page+=1
    query="""query($name: String!, $after: String) {
      repository(owner: "IgorSabirov", name: $name) {
        pullRequests(first: 100, after: $after, orderBy: {field: CREATED_AT, direction: ASC}) {
          pageInfo { hasNextPage endCursor }
          totalCount
          nodes { number state title isDraft headRefOid baseRefName }
        }
      }
    }"""
    cursor=None
    seen=0
    while True:
        params={'query':query,'variables':{'name':repo.split('/')[1],'after':cursor}}
        r=response(urllib.request.Request('https://api.github.com/graphql',
            data=json.dumps(params).encode(),headers={'Authorization':'Bearer '+token,
            'Content-Type':'application/json','User-Agent':'work-register'}))
        if r.get('errors'):
            raise RuntimeError('PR query failed: '+str([x.get('type') for x in r['errors']]))
        conn=r['data']['repository']['pullRequests']
        rows=conn['nodes']
        seen+=len(rows)
        yield [dict(number=p['number'], head={'sha':p['headRefOid']},state=p['state'].lower(),
                    merged_at=p['state']=='MERGED', title=p['title'],draft=p['isDraft'],
                    base={'ref':p['baseRefName']}) for p in rows]
        if not conn['pageInfo']['hasNextPage']:
            check(seen==conn['totalCount'],'PR inventory changed during scan')
            break
        new=conn['pageInfo']['endCursor']
        check(new and new!=cursor,'No pagination progress')
        cursor=new


def manifest(g,repo,rev):
    check(re.fullmatch('[a-f0-9]{40}',rev),'Malformed revision')
    entries=g.entries(rev)
    modes=g.git('ls-tree','-z',rev).split(b'\0')[:-1]
    check(len(modes)==len(NAMES)+1 and all(row.startswith(b'100644 blob ') for row in modes)
          and set(entries)==NAMES|{MARKER} and entries[MARKER][1]==blob_id(marker(repo)),
          'Unknown work-register tree or ownership marker')
    return {p:v[1] for p,v in entries.items()}


def previous(g,repo):
    rows=g.git('for-each-ref','--format=%(objectname)','refs/scanned/heads/work-register').splitlines()
    if not rows:
        return None,None
    check(len(rows)==1,'Ambiguous register ref')
    sha=rows[0].decode()
    oid=manifest(g,repo,sha)['WORKS.json']
    raw=g.bytes(oid)
    check(blob_id(raw)==oid,'Snapshot hash mismatch')
    return sha,json.loads(raw)


def branches(g):
    refs=g.git('ls-remote','--heads','origin','refs/heads/main',REF).decode().splitlines()
    return {name:sha for sha,name in (r.split() for r in refs)}


def send(g,repo,sha):
    # The token is not in the URL or arguments. Credential use is confined to
    # a single Git subprocess, the known origin and the work-register refspec.
    target=f'https://github.com/{repo}.git'
    check(g.git('remote','get-url','--push','origin').decode().strip()==target,'Unexpected remote')
    auth=base64.b64encode(('x-access-token:'+os.environ['GITHUB_TOKEN']).encode()).decode()
    env=dict(g.env,GIT_CONFIG_COUNT='1',GIT_CONFIG_KEY_0='http.https://github.com/.extraheader',
             GIT_CONFIG_VALUE_0='AUTHORIZATION: basic '+auth)
    subprocess.run(['git','-c','http.followRedirects=false','push','--quiet','origin',sha+':'+REF],
                   cwd=g.path,env=env,check=True)


def publish(g,repo,files,expected):
    check(repo in REPOS and os.getenv('GITHUB_REPOSITORY')==repo and
          os.getenv('GITHUB_REF')=='refs/heads/main' and os.getenv('GITHUB_TOKEN') and
          os.getenv('GITHUB_EVENT_NAME') in {'push','schedule','workflow_run','workflow_dispatch'},
          'Publication requires a trusted main workflow')
    check(files.keys()==NAMES and all(isinstance(v,bytes) and 0<len(v)<=MAX_BLOB
                                     for v in files.values()),'Invalid registry output')
    old=manifest(g,repo,expected) if expected else {}
    output={**files,MARKER:marker(repo)}
    wanted={name:blob_id(raw) for name,raw in output.items()}
    check(branches(g).get(REF)==expected,'Registry moved during scan')
    if wanted==old:
        return expected
    entries=[]
    for name in sorted(output):
        oid=g.git('hash-object','-w','--stdin',data=output[name]).decode().strip()
        check(oid==wanted[name],'Blob mismatch')
        entries.append(f'100644 blob {oid}\t{name}\n')
    tree=g.git('mktree',data=''.join(entries).encode()).decode().strip()
    parents=['-p',expected] if expected else []
    sha=g.git('-c','user.name=github-actions[bot]',
              '-c','user.email=41898282+github-actions[bot]@users.noreply.github.com',
              'commit-tree',tree,*parents,'-m','Register works and refresh coverage').decode().strip()
    check(manifest(g,repo,sha)==wanted,'Staged tree mismatch')
    check(branches(g).get(REF)==expected,'Registry moved before publication')
    send(g,repo,sha)
    check(branches(g).get(REF)==sha,'Published ref mismatch')
    return sha
