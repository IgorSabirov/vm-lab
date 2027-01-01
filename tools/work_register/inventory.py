"""Read Git objects as data. Never check out, import or run a source revision."""
import json
import os
import re
import subprocess
from collections import defaultdict
from functools import lru_cache
from pathlib import Path
from urllib.parse import quote

from work_publish import REPOS, api

VM = 'IgorSabirov/vm-lab'
REGISTRY = 'analysis/NOW_RESULTS_SYNTHESIS_20261106/RESULTS_REGISTER.json'
TABLE = 'experiments/RESULTS.md'
ROOTS = {
    'analysis': 'analysis', 'experiments': 'experiment', 'results': 'run',
    'research': 'study', 'reproductions': 'reproduction', 'studies': 'study',
    'papers': 'document', 'reports': 'document', 'works': 'study',
    'closure': 'closure', 'provenance': 'source', 'publications': 'document',
}
AUX = {'analysis/REGISTRY_LINKS', 'analysis/REPOSITORY_INDEX_20261204',
       'analysis/NOW_RESULTS_SYNTHESIS_20261106', 'analysis/FOUNDATIONS_LITERATURE_20261103'}
SKIP = {'results/VM_WORKSPACE_SNAPSHOTS', 'closure/donor_readmes'}
DOC = ('.md', '.html', '.htm', '.pdf', '.tex', '.ipynb', '.rst', '.zip')
SERVICE_DIRS = {'architecture','catalog','continuity','decisions','examples','hypotheses','infra',
                'questions','schemas','templates','tests','third_party','tools','__pycache__'}
SERVICE_DOCS = {'README.md','WORKS.md','AGENTS.md','CONTRIBUTING.md','START_HERE.md',
                'ARCHITECTURE.md','ARCHITECTURE_DECISIONS.md','GUEST_GUIDE.md',
                'IMPLEMENTATION_PLAN.md','PROGRAMME_MAP.md','COPILOT.md','REPORT_FORMAT.md',
                'COMPUTE_AUTHORITY.md','RUNTIME_GATE.md','RESEARCH_LINEAGE.md','RESEARCH_SCOPE.md',
                'SCIENCE_INFRASTRUCTURE_SEPARATION.md','NOW_INTEGRATED_STATUS.md'}
PRIO = ('main', 'open', 'branch', 'closed', 'history', 'archived')


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def pages(repo):
    pulls = {}
    n = 1
    while True:
        batch = api(repo, f'pulls?state=all&sort=created&direction=asc&per_page=100&page={n}')
        require(isinstance(batch, list), 'Missing PR page')
        for p in batch:
            k = p['number']
            sha = p['head']['sha']
            require(isinstance(k, int) and k not in pulls and re.fullmatch('[a-f0-9]{40}', sha),
                    'Duplicate or invalid PR data')
            pulls[k] = dict(sha=sha, state='merged' if p['merged_at'] else p['state'],
                            title=p['title'], draft=p['draft'], base=p['base']['ref'])
        if len(batch) < 100:
            return pulls
        n += 1


class Trees:
    def __init__(self, path):
        self.path = Path(path)
        # No credentials passed to git. Both repositories are public.
        self.env = {k:v for k,v in os.environ.items() if k in ('PATH','HOME','LANG','TMPDIR')}
        self.env.update(GIT_TERMINAL_PROMPT='0', GIT_CONFIG_GLOBAL=os.devnull,
                        GIT_CONFIG_NOSYSTEM='1', GIT_ALLOW_PROTOCOL='https')

    def git(self, *args, data=None):
        return subprocess.check_output(['git', *args], cwd=self.path, input=data, env=self.env)

    def fetch(self, repo):
        require(repo in REPOS, 'Unknown repository')
        self.git('init','--bare','-q')
        self.git('remote','add','origin',f'https://github.com/{repo}.git')
        self.git('config','remote.origin.promisor','true')
        self.git('config','remote.origin.partialclonefilter','blob:none')
        # Fetch graph and trees only, including PRs with a non-main base.
        self.git('fetch','-q','--no-tags','--no-recurse-submodules','--filter=blob:none','origin',
                 '+refs/heads/*:refs/scanned/heads/*','+refs/pull/*/head:refs/scanned/pr/*')
        raw = self.git('for-each-ref','--format=%(objectname) %(refname)','refs/scanned/')
        heads, pr = {}, {}
        for line in raw.decode().splitlines():
            sha,ref = line.split(' ',1)
            _,_,kind,name = ref.split('/',3)
            if kind=='heads' and name!='work-register':
                heads[name] = sha
            elif kind=='pr':
                pr[int(name)] = sha
        require('main' in heads, 'No main')
        return heads,pr

    @lru_cache(maxsize=256)
    def entries(self, tree):
        out = {}
        for item in self.git('ls-tree','-z',tree).split(b'\0'):
            if not item:
                continue
            spec, path = item.split(b'\t',1)
            mode, kind, oid = spec.decode().split()
            if mode in ('040000','100644','100755'):
                out[path.decode()] = (kind,oid)
        return out

    def bytes(self, oid):
        require(re.fullmatch('[a-f0-9]{40}',oid), 'Invalid object id')
        require(int(self.git('cat-file','-s',oid))<=16_000_000, 'Metadata too large')
        return self.git('cat-file','blob',oid)

    def prefetch(self, ids):
        if ids:
            self.git('fetch','-q','--no-tags','--no-recurse-submodules','--no-write-fetch-head',
                     '--stdin','origin', data=('\n'.join(sorted(set(ids)))+'\n').encode())

    def discover(self, sha):
        paths = {}
        def listing(prefix, tree, role):
            for name,(typ,oid) in self.entries(tree).items():
                path = prefix+'/'+name
                if path in SKIP or name.startswith('.'):
                    continue
                if path == 'closure/candidates' and typ=='tree':
                    listing(path,oid,'closure')
                    continue
                if typ=='blob' and (not name.lower().endswith(DOC) or
                                    name.lower() in ('readme.md','index.md','results.md')):
                    continue
                tag = 'inventory' if path in AUX else role
                if typ=='blob' and role in ('run','experiment','source'):
                    tag = 'document'
                paths[path] = (tag,typ,oid)
        for name,(typ,oid) in self.entries(sha).items():
            if typ=='tree' and name in ROOTS:
                listing(name,oid,ROOTS[name])
            elif typ=='tree' and (name=='boundary' or name.endswith('_exp')):
                paths[name] = ('model',typ,oid)
            elif name.startswith('.'):
                continue
            elif typ=='tree' and name=='donor_readmes':
                paths[name] = ('source_bundle',typ,oid)
            elif typ=='tree' and name not in SERVICE_DIRS:
                paths[name] = ('candidate',typ,oid)
            elif typ=='blob' and name.lower().endswith(DOC) and name not in SERVICE_DOCS:
                paths[name] = ('document',typ,oid)
        return paths

    @lru_cache(maxsize=192)
    def base(self, main, sha):
        try:
            return self.git('merge-base',main,sha).decode().strip()
        except subprocess.CalledProcessError as e:
            if e.returncode==1:
                return None
            raise


def address(repo,sha,path,kind):
    return f'https://github.com/{repo}/{kind}/{sha}/'+quote(path,safe='/')


def main_metadata(g, repo, main, roots):
    # Read scientific reference data only at the authoritative main commit.
    meta = defaultdict(dict)
    if repo==VM:
        register = json.loads(g.bytes(g.git('rev-parse',main+':'+REGISTRY).decode().strip()))
        cited = defaultdict(set)
        for r in register['results']:
            for field in ('sources','managed_sources'):
                for path in r.get(field,[]):
                    if not isinstance(path,str):
                        continue
                    target = path.removeprefix('./').split('#')[0]
                    for end in (1,2,3):
                        key='/'.join(target.split('/')[:end])
                        if key in roots:
                            cited[key].add(r['id'])
        for key in roots:
            meta[key]['direct_R'] = sorted(cited[key])
        return meta
    table = g.bytes(g.git('rev-parse',main+':'+TABLE).decode().strip()).decode()
    manifests = {}
    for key,(role,kind,oid) in roots.items():
        if kind!='tree':
            continue
        if role=='run':
            files=g.entries(oid)
            if 'manifest.json' in files:
                manifests[key]=files['manifest.json'][1]
            elif key.startswith('results/RUN-'):
                meta[key]['missing_manifest']=True
        if role=='experiment':
            meta[key].update(protocol='protocol.json' in g.entries(oid), runs=[])
    g.prefetch(list(manifests.values()))
    for key,oid in manifests.items():
        m = json.loads(g.bytes(oid))
        run=m['run_id']
        exp='experiments/'+m['experiment_id']
        require(key=='results/'+run, 'Manifest directory mismatch')
        meta[key].update(experiment_id=m['experiment_id'], recorded_status=m['status'],
                         listed=(key+'/') in table)
        meta[exp].setdefault('runs',[]).append(run)
    return meta


def scan(repo, g, heads, refs, pulls, prior=None):
    main=heads['main']
    current=g.discover(main)
    require(current, 'Empty main inventory')
    meta=main_metadata(g,repo,main,current)
    works={}
    def add(path, info, state, sha, pr=None, branch=None):
        typ,kind,oid=info
        old=works.get(path)
        if not old or PRIO.index(state)<PRIO.index(old['state']):
            rec=dict(id=repo+':'+path,path=path,category=typ,state=state,sha=sha,
                     object=oid,url=address(repo,sha,path,kind))
            if state=='main':
                rec.update(meta.get(path,{}))
            if branch:
                rec['branch']=branch
            if kind=='tree':
                items=g.entries(oid)
                primary=next((x for x in ('README.md','REPORT.md','RESULT.md','RESULTS.md',
                     'VM_RESULT.md','PLAN.md','protocol.json','manifest.json','source.json')
                     if x in items and items[x][0]=='blob'),None)
                if primary:
                    rec['entry']=primary
                if typ in ('experiment','analysis'):
                    rec['components']=sorted(n for n,(k,_) in items.items()
                        if (k=='tree' and ('906' in n or n in ('receipts','named-pairs'))) or
                           n.lower().endswith(('.zip','.html')))
            if old and 'prs' in old:
                rec['prs']=old['prs']
            works[path]=rec
        if pr is not None:
            works[path].setdefault('prs',[]).append(pr)
    for path,info in current.items():
        add(path,info,'main',main)
    # First-parent history recovers packages later removed or moved. Never
    # infer that a rename, a similar name, or a common PR implies ancestry.
    revisions=g.git('rev-list','--first-parent',main).decode().splitlines()
    for sha in revisions[1:]:
        for path,info in g.discover(sha).items():
            if path not in works:
                add(path,info,'history',sha)
    @lru_cache(maxsize=64)
    def diff(sha):
        common=g.base(main,sha)
        if common==sha:
            return {}
        old=g.discover(common) if common else {}
        return {p:i for p,i in g.discover(sha).items() if old.get(p)!=i}
    branch_records={}
    pr_heads=set()
    for number,p in sorted(pulls.items(),reverse=True):
        sha=p['sha']
        # Every open PR must be present at exactly the read SHA. Never publish
        # a partial listing after a fetch race. Closed refs can be retired.
        if p['state']=='open':
            require(refs.get(number)==sha, f'Open PR #{number} moved or is missing')
        if refs.get(number)!=sha:
            p['missing_ref']=True
            continue
        pr_heads.add(sha)
        if p['state']=='merged':
            continue
        changed=diff(sha)
        p['paths']=sorted(changed)
        for path,info in changed.items():
            add(path,info,p['state'],sha,pr=number)
    for name,sha in sorted(heads.items()):
        if name=='main' or sha in pr_heads:
            continue
        changed=diff(sha)
        branch_records[name]=dict(sha=sha,paths=sorted(changed))
        for path,info in changed.items():
            add(path,info,'branch',sha,branch=name)
    # Preserve the last known source when an unmerged branch disappears.
    if prior:
        require(prior['repository']==repo and prior['schema']==1, 'Wrong previous catalog')
        for rec in prior['works']:
            if rec['path'] not in works:
                works[rec['path']]={**rec,'state':'archived'}
    for path,info in current.items():
        require(works[path]['object']==info[2] and works[path]['state']=='main','Incomplete main')
    for number,p in pulls.items():
        for path in p.get('paths',[]):
            require(number in works[path]['prs'],'Incomplete PR record')
    require(len({x['id'] for x in works.values()})==len(works), 'Duplicate ID')
    sources=dict(repository=repo,main=main,main_commits=len(revisions),branches=heads,
                 other_branches=branch_records,pulls=pulls)
    return dict(schema=1,repository=repo,main=main,works=[works[k] for k in sorted(works)]),sources
