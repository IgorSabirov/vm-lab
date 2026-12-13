"""Finite cross-checks and byte comparisons. No search for independence is performed."""
from pathlib import Path
from itertools import product
from fractions import Fraction
import hashlib, json, subprocess, sys, tempfile, zipfile, argparse
import mpmath
BASE=Path(__file__).resolve().parent
def sha(x):return hashlib.sha256(x).hexdigest()
def need(x,*msg):
    if not x: raise ValueError(msg)
def dump(data):
    return json.dumps(data,ensure_ascii=False,indent=2,sort_keys=True)+'\n'

def check_closed_terms():
    # Finite, strict, transitive orders with accessibility i -> j when j<i.
    # This is an independent bounded test of the modal count, not a proof of
    # completeness and not a test of the consistency of PA.
    stats=[]
    for worlds in range(1,13):
        top=(1<<worlds)-1
        def box(mask):
            return sum(1<<i for i in range(worlds) if all(mask>>j & 1 for j in range(i)))
        def boolean_closure(generators):
            parts=[top]
            for g in generators:
                parts=[c for p in parts for c in (p&g,p&(top^g)) if c]
            ans={0}
            for p in parts:ans|={x|p for x in ans}
            return ans,parts
        terms={0,top}
        levels=[]
        a=0
        for depth in range(worlds):
            if depth:
                generators={box(x) for x in terms}
                terms,parts=boolean_closure(generators)
                a=box(a)
                levels.append(a)
            need(len(terms)==2**(depth+1),worlds,depth)
            need(terms==boolean_closure(levels)[0])
            rows={''.join(str(x>>i&1) for x in levels) for i in range(worlds)}
            need(rows=={'0'*i+'1'*(depth-i) for i in range(depth+1)})
            if worlds==12:
                stats.append({'depth':depth,'classes':len(terms),'rows':sorted(rows)})
        for x in range(top+1):
            need(box((top^box(x))|x)==box(x))
    return stats



def check_cover():
    # Allow either order of the cuts. Enumerate all strict chains 0<a<b<1
    # in finite power sets using one of 3 nonempty layers for each point.
    count=0
    rules=set()
    alphabet={(1,0),(0,1),(1,1)}
    for n in range(3,8):
        top=(1<<n)-1
        for partition in product(range(3),repeat=n):
            if len(set(partition))<3:continue
            a=sum(1<<j for j,v in enumerate(partition) if v==2)
            b=sum(1<<j for j,v in enumerate(partition) if v>=1)
            for x,y in [(a,b),(b,a)]:
                covers=[(u,v) for u in (x,x^top) for v in (y,y^top) if u|v==top]
                need(len(covers)==1 and set(covers[0])=={a^top,b})
                u,v=covers[0]
                seen={((u>>j)&1,(v>>j)&1) for j in range(n)}
                need(seen==alphabet)
                count+=1
    for s,x,y in product(sorted(alphabet),repeat=3):
        if all(s[i]==x[i]+y[i] for i in [0,1]):
            rules.add((s,x,y))
    need(len(rules)==2 and all(r[0]==(1,1) and {r[1],r[2]}=={(1,0),(0,1)} for r in rules))
    return {'strict_chains_both_orders':count,'ordered_conserving_rules':[[list(x) for x in r] for r in sorted(rules)]}



def check_maps():
    # Directly enumerate candidate decoders for f|(p,h); h may be chosen locally.
    tests=0
    histogram={}
    for n in range(1,5):
        for p in product(range(2),repeat=n):
            for f in product(range(3),repeat=n):
                m=max(len({v for c,v in zip(p,f) if c==a}) for a in set(p))
                factors=any(all(d[c]==v for c,v in zip(p,f)) for d in product(range(3),repeat=2))
                need(factors==(m==1))
                def can_tag(k):
                    for h in product(range(k),repeat=n):
                        if all((p[i],h[i])!=(p[j],h[j]) or f[i]==f[j]
                               for i in range(n) for j in range(i)):
                            return True
                    return False
                best=next(b for b in range(3) if can_tag(2**b))
                need(best==(m-1).bit_length())
                tests+=1
                histogram[str(best)]=histogram.get(str(best),0)+1
    return {'pairs':tests,'min_bits_counts':histogram}

def check_questions():
    # A finite Boolean model of the gluing identity ONLY. Prefix-local
    # questions vary with the prefix. This does not construct Rosser sentences.
    stats=[]
    for k in range(1,11):
        answers=set()
        for row in product((0,1), repeat=k):
            prefix=()
            for j in range(k):
                def local(s):return row[j]^((sum(s)+j)%2)
                glued=any(s==prefix and local(s) for s in product((0,1),repeat=j))
                need(glued==local(prefix))
                prefix+=int(glued),
            answers.add(prefix)
        need(len(answers)==2**k)
        stats.append([k,len(answers),(len(answers)-1).bit_length()])
    return stats

def check_witnesses():
    # Arbitrary synthetic finite proof/refutation flags. The tail after N is unknown.
    checked=0; nonzero=0
    for flags in product(range(4),repeat=7):
        a=Fraction(0)
        first_pos=next((i for i,f in enumerate(flags) if f&1),7)
        first_neg=next((i for i,f in enumerate(flags) if f&2),7)
        for n,t in enumerate(flags):
            d=(t&1)!=0 and not any(u&2 for u in flags[:n+1])
            a+=Fraction(int(d),2**(n+1))
            need((a>0)==(first_pos<min(n+1,first_neg)))
            need(0<=a<=1-Fraction(1,2**(n+1)))
            checked+=1
        nonzero+=int(bool(a))
    return {'prefix_checks':checked,'positive_final_partial_sum':nonzero,'inputs':4**7}

def repeat_packages(tmp):
    results={}
    for z in sorted((BASE/'protocols').glob('*.zip')):
        with zipfile.ZipFile(z) as ar:
            for n in ar.namelist():need((tmp/n).resolve().is_relative_to(tmp))
            ar.extractall(tmp)
        p=tmp/z.stem
        def run(*cmd):
            r=subprocess.run(cmd,cwd=p,capture_output=True,check=False)
            need(not r.returncode,cmd,r.stderr.decode()[-900:],r.stdout.decode()[-500:])
            return r.stdout
        verified=run(sys.executable,'check_manifest.py','verify','.')
        out=run('sh','reproduce.sh',str(tmp/('redo_'+z.stem)))
        results[z.stem]={'archive_sha256':sha(z.read_bytes()),'manifest':verified.decode().strip(),
                         'reproduce':'pass'}
    need(len(results)==6)
    return results

def run_repo(root):
    import numpy,scipy
    meta=json.loads((BASE/'data/github.json').read_text())
    for item in meta['files']:
        b=(root/item['path']).read_bytes()
        need(hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()==item['git_blob'],item)
    d=root/'analysis/R141_R148_MODEL'
    hashes={}
    def run(program,reference):
        r=subprocess.run([sys.executable,'-B',str(d/program)],capture_output=True,check=True,cwd=d)
        need(r.stdout==(d/reference).read_bytes(),program)
        hashes[program]=sha(r.stdout)
        return json.loads(r.stdout)
    a=run('name_arithmetic/replay.py','name_arithmetic/results.json')
    b=run('code/active_triple_receipt.py','results/active_triple_receipt.json')
    syn=a['external_syntax']
    need(syn['diagonal_code_bits']==6590 and syn['rejected_certificates']==3 and syn['proof_lines']==4)
    t=a['R141_preparation']
    need(t['mean_matrices_equal'])
    traj={word:[x['length'] for x in trace] for word,trace in t['traces'].items()}
    need(traj=={'010111':[6,4,6,8,9],'011011':[6,4,6,8,10]})
    per=b['periodic']; times=per['full_named_returns']
    ws=[per['rows'][i]['origin_sheet'] for i in times]
    need(per['words']==[13,2,2] and times==[0,6,12] and ws==[0,-1,-2])
    bits=[[r['bit'],r['blank_bit']] for r in b['minimal']['rows'][2:5]]
    need(bits==[[0,1]]*3)
    return dict(sha256=hashes,commit=meta['revision'],lengths=traj,times=times,winding=ws,
                bits_required=(len(set(ws))-1).bit_length(),b2=bits,syntax={k:syn[k] for k in
                ['theory','axioms_checked','proof_lines','diagonal_code_bits','internal_ADD_diagonalization',
                 'expanded_base_language_fixed_point','rejected_certificates']},rings=a['ring_conjugacy'])

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--repo',type=Path,help='local vm-lab checkout at the pinned revision')
    parser.add_argument('--record',action='store_true',help='write reference files in a new build')
    opts=parser.parse_args()
    res={'cover':check_cover(),'modal_chains':check_closed_terms(),'finite_maps':check_maps(),'finite_gluing':check_questions(),'finite_witnesses':check_witnesses()}
    with tempfile.TemporaryDirectory() as tmp:
        res['protocols']=repeat_packages(Path(tmp).resolve())
    def compare(name,results):
        p=BASE/'data'/name
        if opts.record:
            with p.open('x') as out:out.write(dump(results))
        else:need(json.loads(p.read_text())==results,name)
        print(name,'OK',sha(dump(results).encode()))
    compare('checks.json',res)
    if opts.repo: compare('replay219.json',run_repo(opts.repo.resolve()))
    else: print('PR 219 skipped. Supply --repo to verify the two GitHub programs.')
if __name__=='__main__':main()

