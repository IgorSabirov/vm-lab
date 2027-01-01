"""Check all accepted holdout returns using the separate ToV reference and export counterexamples."""
from independent import *
import importlib.util,tempfile,hashlib
with tempfile.TemporaryDirectory() as tmp:
    p=Path(tmp)/'ref.py';q=blob('ADD_Hidden','r130_reference.py')
    assert hashlib.sha256(q).hexdigest()=='d46a47443e610ffe42a0160aaae0487e6c0a9be9e6b96bf72ce39962cf7cf9a1'
    p.write_bytes(q);spec=importlib.util.spec_from_file_location('ref',p)
    r=importlib.util.module_from_spec(spec);spec.loader.exec_module(r)
d=collections.defaultdict(list);checks=[];traces=[]
for n in (9,10):
    for x in csv.DictReader((out.parent/'extension'/f'holdout_{n}.csv').open()):
        d[(n,x['profile'],x['C'],x['J'])].append(x)
for key,group in d.items():
    mixed=len(set(x['return_2h'] for x in group))>1
    for x in group:
        s=x['word'];h=int(x['h']);X=r.named(tuple(int(j,16) for j in s))
        for sign,op in (('+',r.forward),('-',r.backward)):
            Y=X;hit=0;jac=F(0)
            for i in range(2*h+1):
                m=r.word(Y);a,b=groups(m)
                if i<h:hit+=a==b;jac+=F(len(a&b),len(a|b))
                if mixed:traces.append(dict(n=key[0],profile=key[1],start=s,sign=sign,t=i,word=''.join('%x'%v for v in m),J_t=str(F(len(a&b),len(a|b))),return_named=int(r.equal(X,Y)),name_mask_list=repr(Y)))
                if i<2*h:Y=op(Y,(1,-1))
            assert F(hit,h)==F(x['C']) and jac/h==F(x['J'])
            assert int(r.equal(X,Y))==int(x['return_2h'])
            checks.append(dict(**x,sign=sign,ref_return=int(r.equal(X,Y)),mixed=int(mixed)))
table('reference.csv',checks);table('witness_traces.csv',traces)
table('witnesses.csv',[r for r in checks if r['mixed'] and r['sign']=='+'])
print(len(checks),'checks of C,J and named return in both directions. All passed.')
