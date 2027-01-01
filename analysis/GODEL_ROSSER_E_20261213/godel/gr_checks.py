"""Independent finite controls for the GR extension. No imports from the previous test suite."""
from pathlib import Path
import itertools as it
import json, sys, argparse, hashlib
BASE=Path(__file__).resolve().parent

def require(cond):
    if not cond: raise AssertionError
def ops():
    result=[]
    for n in [1,2,4,8]:
        t=n-1
        idem=both=0
        for values in it.product(range(n),repeat=t):
            f=values+(t,)
            if not all(f[y]==y for y in f): continue
            idem+=1
            if all(f[(t^f[x])|x] & (t^f[x])==0 for x in range(n)):
                both+=1
                require(f==(t,)*n)
        require(both==1)
        result.append(dict(elements=n,top_preserving=n**t,idempotent=idem,also_Loeb=both))
    return result

def orders(n):
    edges=[(i,j) for i in range(n) for j in range(n) if i!=j]
    for edgeset in range(1<<len(edges)):
        r=[0]*n
        for k,(i,j) in enumerate(edges):
            if edgeset>>k&1:r[i]|=1<<j
        if all(not (r[i]>>j&1) or not (r[j]&~r[i]) for i in range(n) for j in range(n)):
            yield tuple(r)

def subsets(mask,n):
    return [v for v in range(1,1<<n) if (v&mask)==v]
def allowed(r):
    n=len(r)
    options=[]
    for i,successors in enumerate(r):
        if successors: options.append([successors]);continue
        region=(1<<n)-1
        for ancestors in r:
            if ancestors>>i&1:region &= ancestors
        options.append(subsets(region,n))
    return list(it.product(*options))

def check_s(r,s):
    # Direct translation of Definition 3.3 and seriality in 2311.10583.
    for i,succ in enumerate(r):
        if not s[i] or (succ&~s[i]):return False
        for j in range(len(r)):
            if (succ>>j)&1 and (s[j]&~succ or not (s[j]&succ)):return False
            if (s[i]>>j)&1 and succ and not (succ>>j)&1:return False
    return True

def box(r,value):
    return sum(1<<i for i,v in enumerate(r) if v&~value==0)

def frames():
    result=[]
    for n in range(1,5):
        nt=ns=worlds=0
        top=(1<<n)-1
        rows=set()
        found=False
        for r in orders(n):
            nt+=1
            a=box(r,0); b=box(r,a)
            rels=allowed(r)
            if n<=3:
                direct={s for s in it.product(range(1<<n),repeat=n) if check_s(r,s)}
                require(direct==set(rels))
            ns+=len(rels)
            # Check equivalence of the two context tests at all points.
            require(box(r,top^a)==a)
            for s in rels:
                require(check_s(r,s))
                require(box(s,0)==0)
                require((box(r,top^a)^box(r,top^box(s,0)))==(top^a))
                require((b^box(r,box(s,0)))==(b&~a))
            for i in range(n):
                vals={(box(s,a)>>i)&1 for s in rels}
                negvals={(box(s,top^a)>>i)&1 for s in rels}
                if len(vals)>1:found=True
                for m1,m2 in it.product(vals,negvals):
                    rows.add((a>>i&1,b>>i&1,m1,m2))
                if (b&~a)>>i&1:
                    worlds+=1
                    # Inductive step at height one. Any subterm uniformly
                    # false or true over these leaves remains so under S.
                    require(r[i] and not (r[i]&~a))
                    for s in rels:
                        for sub in [0,r[i]]:
                            require(box(s,sub)&r[i]==sub)
        require(nt==[1,3,19,219][n-1])
        require(found==(n>=3))
        if n>=3:require(len(rows)==6)
        result.append(dict(n=n,strict_labelled_orders=nt,relation_pairs=ns,
                           height_one_points_by_order=worlds,syntax_split=found,
                           tuples=sorted(''.join(map(str,row)) for row in rows)))
    return result

def independent_bits():
    # r: 0 isolated, 1 -> 2. A_i = (box false and propositional truth_i).
    # All A_i have the same extension. The relation at 0 can select either
    # 0 or 1, independently per argument string.
    r=(0,4,0); a=box(r,0)
    choices=((2,4,4),(1,4,4))
    require(all(check_s(r,s) for s in choices))
    results=[]
    for m in range(1,13):
        rows=set()
        for word in it.product((0,1),repeat=m):
            values=[box(choices[bit],a) for bit in word]
            for i in range(3):
                rows.add(tuple(v>>i&1 for v in [a,box(r,a),*values]))
        # The third layer also needs a point of height 2.
        chain=(6,4,0)
        s=(6,4,4)
        require(check_s(chain,s))
        a2=box(chain,0)
        rows.add(tuple(v&1 for v in [a2,box(chain,a2),*[box(s,a2)]*m]))
        require(len(rows)==2**m+2)
        results.append([m,len(rows)])
    return results

def step(state,sign,N,binary=False):
    if sign==0 or sign*state<0:return state
    length=N if binary and sign<0 else N+1
    return sign*((abs(state)+1)%length)
def signof(x):return (x>0)-(x<0)
def reversible():
    rows=[]
    for N in range(1,10):
        for binary in [False,True]:
            states=list(range(-N+int(binary),N+1))
            for symbol in (-1,0,1):
                require(sorted(step(x,symbol,N,binary) for x in states)==states)
            count=0;reached=set()
            for word in it.product((-1,0,1),repeat=N):
                state=0
                expected=next((x for x in word if x),0)
                for symbol in word:state=step(state,symbol,N,binary)
                require((state>0)==(expected>0) if binary else signof(state)==expected)
                reached.add(state)
                count+=1
            require(len(reached)==len(states))
            rows.append([N,'binary' if binary else 'three',len(states),count])
    # independent search for smaller time-independent machines at N=2
    for q,binary in [(4,False),(3,True)]:
        for maps in it.product(it.permutations(range(q)),repeat=3):
            outputs=set()
            for x,y in it.product((-1,0,1),repeat=2):
                outcome=x or y
                outputs.add((maps[y+1][maps[x+1][0]],int(outcome>0) if binary else outcome))
            require(len(outputs)>len({x for x,y in outputs}))
    return rows

def certificate(repo):
    meta=json.loads((BASE/'data/github.json').read_text())
    for item in meta['files']:
        b=(repo/item['path']).read_bytes()
        require(hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()==item['git_blob'])
    directory=repo/'analysis/R141_R148_MODEL/name_arithmetic'
    sys.dont_write_bytecode=True
    sys.path.insert(0,str(directory))
    import logic as L
    z=L.Z
    target=L.eq(z,z)
    neg=L.neg(target)
    pp=int(json.loads((directory/'results.json').read_text())['external_syntax']['proof_code_decimal'])
    # An explicit short certificate of 0=0, read in the very same checker.
    short=L.proof_code([(target,'refl',())])
    B=L.neg(L.BOT)
    truth=L.proof_code([(B,'taut',())])
    require(L.proof(short,L.code(target)) and L.proof(pp,L.code(target)) and L.proof(truth,L.code(B)))
    alternate=L.eq(L.numeral(0),L.numeral(0))
    altproof=L.proof_code([(alternate,'refl',())])
    matrix=[[int(L.proof(cert,L.code(goal))) for goal in (target,alternate)]
            for cert in [pp,short,altproof]]
    require(matrix==[[1,0],[1,0],[0,1]])
    codes=sorted({0,1,short,truth,pp})
    output=[]
    for formula in [target, L.BOT]:
        w=[]
        for p in codes:
            plus=L.proof(p,L.code(formula))
            minus=L.proof(p,L.code(L.neg(formula)))
            require(not (plus and minus))
            w.append(int(plus)-int(minus))
        for order in it.permutations(w):
            state=0
            for symbol in order:state=step(state,symbol,len(w))
            require(signof(state)==next((x for x in order if x),0))
        output.append(w)
    require(output[0].count(1)==2 and output[1].count(-1)==1)
    return dict(syntax_matrix=matrix,conclusion_codes=[str(L.code(f)) for f in (target,alternate)],sample_codes=[str(n) for n in codes],equal_zero=output[0],bottom=output[1],
                scope='selected certificates only, never an exhaustive proof search')

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--repo',type=Path)
    parser.add_argument('--record',action='store_true')
    args=parser.parse_args()
    def emit(name,obj):
        f=BASE/'data'/name
        if args.record:
            with f.open('x') as out:out.write(json.dumps(obj,indent=2,sort_keys=True)+'\n')
        else:require(json.loads(f.read_text())==obj)
        print(name,'OK')
    emit('GR.json',dict(operators=ops(),frames=frames(),patterns=independent_bits(),reversible=reversible()))
    if args.repo:emit('GR_Q.json',certificate(args.repo.resolve()))
if __name__=='__main__':main()

