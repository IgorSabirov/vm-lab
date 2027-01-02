"""Finite conditional fibres; input R130 folder, output folder. First changed reverse I."""
import sys,csv,itertools,json,collections as C
from pathlib import Path
from functools import lru_cache as memo
R=Path(sys.argv[1]);out=Path(sys.argv[2]);out.mkdir(parents=True,exist_ok=True)
sys.path.insert(0,str(R/'readout'))
from law import step,Q,L,decode,encode,read,same,display
def write(name,h,rows):
    with (out/name).open('w',newline='') as f:
        z=csv.writer(f,lineterminator='\n');z.writerow(h.split());z.writerows(rows)
def norm(w):return min(w[i:]+w[:i] for i in range(len(w)))
def word(w):return norm(decode(w))
@memo(None)
def O(w):return norm(bytes(bool(c&5)+2*bool(c&10) for c in w))
@memo(None)
def cmd(w):
    v,e,op=step(w);a=bytearray(bool(c&5)+2*bool(c&10) for c in w)
    for t in op:a[t//4]+=4+4*(t%4)
    return (len(w)-len(v),tuple(sorted(t%4 for t in op)),norm(bytes(a)))
def turn(w,i):return w[i:]+w[:i]
def catalog():
    clean={};d={};E={};om={};new={};nxt={}
    for r in read(R/'JointWrites_906/inputs/G3.csv'):
        w=norm(Q(decode(r['start']).translate(L)))
        if w in clean:continue
        X=[];D=[];H=[];M=[]
        for j in range(72):
            v,e,op=step(w);v=norm(v);X.append(w);D.append(8+len(w)-len(v));H.append(e);M.append(O(w));nxt[w]=v;w=v
        assert w==X[0]
        for j,w in enumerate(X):
            clean[w]=r['start']
            d[w]=turn(bytes(D),j)[::-1];E[w]=turn(bytes(H),j)[::-1]
            om[w]=tuple(turn(M,j)[::-1]);new[w]=turn(bytes(D),j)
    assert len(clean)==31428 and len(set(clean.values()))==734
    return clean,d,E,om,new,nxt
clean,d,E,om,future,nxt=catalog()
byY=C.defaultdict(dict);items=[]; forward=0
for i,r in enumerate(read(R/'JointWrites_906/allcol/actual_paths.csv'),1):
    if int(r['minimum'])<0:continue
    if r['dir']!='-1':forward+=1;continue
    x=word(r['preI']); y=word(r['other']); b=int(r['minimum'])
    assert O(x)==O(y) and clean[x]==r['orbit']
    byY[y][x]=min(b,byY[y].get(x,99))
    items.append((i,x,y,b,r['path_preI'].split()))
assert forward==0 and len(items)==29126 and len(byY)==24608
def fibres(b,healthy):
    g={y:sorted(x for x,q in items.items() if q<=b) for y,items in byY.items()}
    g={y:xs for y,xs in g.items() if xs}
    if healthy:
        for x in clean:g.setdefault(x,[]).append(x)
    return g
def pairs(xs):
    return itertools.combinations(xs,2)
def depth(h,g):
    return next((k+1 for k in range(min(len(h),len(g))) if h[k]!=g[k]),-1)
def enc(t):return ''.join(format(k,'x') for k in t)
def signed(t):return ' '.join(str(u-8) for u in t)
