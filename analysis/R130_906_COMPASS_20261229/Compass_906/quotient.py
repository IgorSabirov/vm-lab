from classify import *
def canon(y):
 idx=next(i for i,(_,m) in enumerate(y) if m&5)
 return u.word(y[idx:]+y[:idx])
def test(w,l):
 c={w};todo=[w]
 while todo:
  x=todo.pop()
  for rev in [0,1]:
   for y in u.step({r.initial(x):r.ONE},l,1,rev,0,1):
    k=canon(y)
    if len(k)>14: return -1,set()
    if k not in c:c.add(k);todo.append(k)
 return len(c),c
import sympy as s
def matrix(w,l):
 d,ss=test(w,l);vs=sorted(ss);m=s.zeros(d)
 for j,v in enumerate(vs):
  for k,(a,b) in u.step({r.initial(v):r.ONE},l,1,False,0,1).items():m[vs.index(canon(k)),j]+=(s.Integer(a)+b*s.I)/4
 assert (m.H*m).applyfunc(s.expand)==s.eye(d)
 return m,vs
def bounded(w,l):
    m,vs=matrix(w,l)
    p=m.to_DM().to_field().charpoly()
    x=s.Symbol('x')
    p=s.Poly.from_list([a.as_expr() if hasattr(a,'as_expr') else a for a in p],gens=x,extension=s.I)
    pn=s.Poly(s.expand(p.as_expr()*p.as_expr().conjugate().subs(s.conjugate(x),x)),x,domain=s.QQ)
    cyc=s.Poly(1,x,domain=s.QQ)
    for factor,exp in pn.factor_list()[1]:
        if factor.monic().is_cyclotomic:cyc*=factor.monic()
    # Exact witnesses for all columns of this component
    a=m.to_DM().to_field()
    b=a.eye(a.shape,a.domain)
    out=b.zeros(a.shape,a.domain).to_dense()
    for coeff in cyc.all_coeffs():
        out=a*out+b*a.domain.convert(coeff)
    hit={vs[j] for i,j in out.to_dok()}
    return vs,hit,str(p.as_expr()),str(cyc.as_expr())
def run_q(path):
    rows=list(csv.DictReader(open(path/'one.csv')))
    cache={}; stats=Counter()
    with (path/'bounded.csv').open('w') as f:
        wr=csv.writer(f,lineterminator='\n')
        wr.writerow('law representative dimension max_length characteristic cyclotomic_part nonperiodic all_words'.split())
        for rec in rows:
            law,w=rec['law'],rec['word']
            if rec['class']=='open':
                if (law,w) not in cache:
                    vs,hit,p,cyc=bounded(w,law)
                    wr.writerow([law,w,len(vs),max(map(len,vs)),p,cyc,len(hit),' '.join(vs)])
                    for z in vs: cache[law,z]='bounded_aperiodic' if z in hit else 'open'
                rec['class']=cache[law,w]
            stats[law,int(rec['n']),rec['class']]+=1
    with (path/'classification.csv').open('w') as f:
        wr=csv.writer(f,lineterminator='\n')
        fields=['ray','period','escape','bounded_aperiodic','open']
        wr.writerow(['law','n','total']+fields)
        for law,n in sorted(set((a,b) for a,b,c in stats)):
            wr.writerow([law,n,9*n]+[stats[law,n,k] for k in fields])
    assert all(c!='open' for a,b,c in stats)
if __name__=='__main__':run_q(Path(sys.argv[1]))
