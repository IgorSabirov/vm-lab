"""G inverse, exact raw-contact alias in two covers of 906.
python3 raw_cover.py path/to/certificates.json > raw_cover.csv
This finite check relies on the 906 inverse symbolic certificate for its tail proof.
"""
import csv, json, sys
from pathlib import Path

def parse(w):
    a=b=0
    z=[]
    for c in w:
        m=int(c,16)
        z.append((m,a if m&5 else None,b if m&10 else None))
        a+=bool(m&5)
        b+=bool(m&10)
    return z

def inverse_pre(z):
    # Inverse colour permutation, then A moves right relative to B.
    nodes=[]
    for m,a,b in z:
        inv=((m>>2)|((m&3)<<2))^((m&3) if a!=None and b!=None else 0)
        nodes.append((inv,a,b))
    return [((nodes[j-1][0]&5)|(v&10),nodes[j-1][1],b) for j,(v,_,b) in enumerate(nodes)]

def geometry(y):
    if (y[-1][0],y[0][0]) in ((1,2),(8,4)):y=y[-1:]+y[:-1]
    z=[];j=0
    while j<len(y):
        v,a,b=y[j]
        if v==3:z.extend([(1,a,None),(2,None,b)])
        elif v==12:z.extend([(8,None,b),(4,a,None)])
        elif j+1<len(y) and (v,y[j+1][0]) in ((1,2),(8,4)):
            _,c,d=y[j+1]
            z.append((v+y[j+1][0],a if v==1 else c,d if v==1 else b))
            j+=1
        else:z.append(y[j])
        j+=1
    return z

def main():
    if not __debug__:raise RuntimeError('Run without -O')
    r=next(v for v in json.loads(Path(sys.argv[1]).read_text()) if v['word']=='906' and v['sign']==-1)
    assert [r[i] for i in ['anchor','duration0','duration_slope','delta_L','passages_per_pair','kappa']]==[62,78,16,2,8,'1/4']
    assert r['contacts'][0]==[[3,0,'9'],[10,2,'3'],[11,2,'C'],[21,4,'E'],[33,6,'E'],[44,8,'F'],[54,10,'7'],[73,14,'9']]
    counts={};lengths={}
    wr=csv.writer(sys.stdout,lineterminator='\n')
    wr.writerow(['copies','t','A','B','mask_or_edge','meeting','passage','length'])
    T=2048
    for d in [1,4,8]:
        z=parse('906'*d)
        lengths[d]=[]
        whole=[];raw=[];passes=[];merges=[]
        for t in range(T):
            lengths[d].append(len(z))
            y=inverse_pre(z)
            for i,(m,a,b) in enumerate(y):
                if a!=0:continue
                tok=format(m,'X')
                n,c,e=y[(i+1)%len(y)]
                if (m,n)==(1,2):b=e;tok='12'
                if b==None or b%2:continue
                assert b==2*((1+len(whole))%d),(t,b,len(whole))
                if m!=3:whole.append(t)
                if b==(0 if d==1 else 6):
                    wr.writerow([d,t,0,b,tok,int(tok!='12'),int(tok!='3'),len(z)])
                    if tok!='12':raw.append((t,tok))
                    if tok=='12':merges.append(t)
                    if tok!='3':passes.append(t)
            z=geometry(y)
        if d==1:
            assert [i for i in whole if i<62]==[3,9,17,27,36,44,52,59]
            continue
        assert raw==[(8*k*k+58*k+17,'E') for k in range(T) if 8*k*k+58*k+17<T]
        assert merges==([8*k*k+66*k+52 for k in range(T) if 8*k*k+66*k+52<T] if d==4 else [])
        assert all(u==d*v for u,v in zip(lengths[d],lengths[1]))
        counts[d]=raw
    assert counts[4]==counts[8]
if __name__=='__main__':main()
