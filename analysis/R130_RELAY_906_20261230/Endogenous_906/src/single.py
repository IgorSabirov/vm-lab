"""Minimal one-carrier control (A0), separate from simultaneous registration on all lines."""
from confirm import *
def run():
    out=[];c=Counter();miss=0
    for q in csv.DictReader(open('out/single.csv')):
        if q['all6']=='1':continue
        w=q['word'];s=int(q['sign']);assert set(q['acols'])==set('123')
        z=dense.parse(w);p=0;orig=canon(z);reject=None;fresh=0
        for t in range(256):
            y,z=dense.step(z,s)
            if canon(z)==orig:p=t+1;break
            if t>=128:
                for i,j,*_ in marks(y,s):
                    if i:continue
                    x=next((verify.decode(m)[0]for m,a,b in y if (a,b)==(i,j)),1 if s<0 else 2)
                    if x!=int(q['acols'][j]):reject=t;break
            if reject!=None:break
        row=[w,s,p]
        if p:r=['period','','','','','','','']
        elif reject!=None:r=['slip',reject,'','','','','','']
        else:
            cert=induct.find(w,s,2300)
            if 'period_blocks' not in cert:
                r=['unresolved','','','','','','',''];miss+=1
            else:
                B,C=body(cert)
                sets=[{x for a,b,i,j,x,y in B if i==0 and j==u}for u in range(3)]
                fixed=sum(map(len,sets))==3 and len(set.union(*sets))==3
                same=all(sets[u]=={int(q['acols'][u])} for u in range(3))
                result='fixed'if same else 'new'if fixed else 'vary'
                r=[result,'',cert['kappa'],cert['anchor'],cert['period_blocks'],cert['duration0'],cert['duration_slope'],cert['delta_L']]
        out.append([*row,*r]);c[s,r[0],r[2]]+=1
    write('weaker','word sign period result t_mismatch kappa anchor steps duration slope g',out)
    print(c,miss)
if __name__=='__main__':run()
