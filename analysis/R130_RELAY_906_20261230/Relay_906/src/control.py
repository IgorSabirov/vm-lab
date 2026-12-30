"""Independent dynamics by lists of pairs of base-four ports, then comparison by masks."""
import csv,json
from collections import Counter
from pathlib import Path
import dense
from aliases import marks
from confirm import write,canon,cut
def pair(m):
    return (m&1)+2*((m>>2)&1),((m>>1)&1)+2*(m>>3)
def word(txt):return [pair(int(c,16))for c in txt]
def string(z):return ''.join('%X'%((x&1)+2*(y&1)+4*(x//2)+8*(y//2))for x,y in z)
def interaction(z):
    w=[];runs=Counter()
    # Treat the seam once. A right endpoint is replaced by its partner's output.
    for i,(a,b)in enumerate(z):
        v=(a,b);left=z[i-1];right=z[(i+1)%len(z)]
        if a==b==1:w.extend([(1,0),(0,1)]);runs['3']+=1
        elif a==b==2:w.extend([(0,2),(2,0)]);runs['C']+=1
        elif (v,right)==((1,0),(0,1)):w.append((1,1));runs['12']+=1
        elif (v,right)==((0,2),(2,0)):w.append((2,2));runs['84']+=1
        elif (left,v) not in [((1,0),(0,1)),((0,2),(2,0))]:w.append(v)
    return w,runs
def slide(z,s):return [(z[(i+s)%len(z)][0],b)for i,(a,b)in enumerate(z)]
def colour(z,s,law):
    new=[];J=[0,0]
    for a,b in z:
        def op(x):
            if x==0 or law=='F':return x
            if law=='S' or not (a*b):return 3-x if x<3 else 3
            return 1+(x-1+s)%3
        u,v=op(a),op(b)
        if (a==3)!=(b==3) and (a==3,b==3)==(v==3,u==3):J[int(b==3)]+=1
        new.append((u,v))
    return new,J
def step(z,s,law):
    if s<0:
        post,J=colour(z,s,law);f=slide(post,s);v,counts=interaction(f)
    else:
        f=z;post,counts=interaction(f);v,J=colour(slide(post,s),s,law)
    return f,v,counts,J
def simulate(w,s,law,n):
    dense.law=law;z=word(w);tags=dense.parse(w)
    for j in range(n):
        f,v,counts,J=step(z,s,law)
        ft,vt=dense.step(tags,s)
        assert string(f)==cut(ft) and string(v)==cut(vt)
        assert canon(dense.step(vt,-s)[1])==canon(tags)
        old=string(z);undo=string(step(v,-s,law)[1]);assert len(old)==len(undo) and old in undo+undo
        t=string(f);D=s*(len(v)-len(z));work=counts['3']+counts['C'];mer=counts['12']+counts['84']
        assert D==s*(work-mer)
        E=sum(bool(x*y and (x,y)!=((2,2)if s==1 else(1,1)))for x,y in f)+counts['84'if s==1 else'12']
        assert E==len(marks(ft,s))
        Y=sum(x>=2 and y%2==1 for x,y in f)
        A=sum(x==3 for x,y in f);B=sum(y==3 for x,y in f)
        if law=='G':
            post=string(v if s>0 else z)
            assert J==[post.count(x)for x in ('B7'if s>0 else'7B')]
        else:assert J==[0,0]
        yield dict(length=len(v),D=D,T=sum(int(bool(x*y))for x,y in f),E=E,Y=Y,splits=work,merges=mer,
                 Y2=int(any(a==2 and m&6==6 for m,a,b in ft)),E02=int(any((a,b)==(0,2)for a,b,*v0 in marks(ft,s))),
                 q31=t.count('7'),q13=t.count('B'),toB=J[0],toA=J[1],A3=A,B3=B,actions=' '.join(sorted(counts.elements())),masks=t)
        tags=vt;z=v
def summary():
    templates={'A':'111111221212222222112121','B':'111112111121222221222212'}
    tr={}
    for key,w in templates.items():
        for i in range(24):
            for sign in (1,-1):
                for law in 'FSG':
                    tr[key,sign,i,law]=list(simulate(w[i:]+w[:i],sign,law,24))
    N=0
    for r in csv.DictReader(open('inputs/four_ring.csv')):
        v=tr[r['word'],int(r['sign']),int(r['cut']),r['law']][int(r['step'])-1]
        for key in 'length D T E Y splits merges Y2 E02'.split():assert int(r[key])==v[key],(r,key,v)
        N+=1
    assert N==6912
    ctrls=[];series=[]
    for key,w in {'7BC':'7BC','46980':'46980',**templates}.items():
        n=320 if key==w else 24
        for s in (1,-1):
            for law in 'FSG':
                rows=list(simulate(w,s,law,n))
                for j,r in enumerate(rows):
                    series.append([key,s,law,j,*r.values()])
                ss,mm,e,p,b,y=[sum(z[c] for z in rows)for c in ('splits','merges','E','toA','toB','Y2')]
                assert rows[-1]['length']==len(w)+ss-mm
                ctrls.append([key,s,law,n,rows[-1]['length'],ss,mm,sum(bool(z['splits'] and z['merges']and z['D']==0)for z in rows),e,p,b,y])
    write('control','word sign law steps length splits merges compensated E L_toA L_toB Y2',ctrls)
    write('raw','word sign law j '+' '.join(rows[0]),series)
    print(N,'rows, nine values per row vs Four_906. Signed independent controls',len(series))
def panel():
    files=[];data={};areas=[]
    for d,w in zip([-2,0,2],['400A01020000050080000','400A00010200050080000','400A00000102050080000']):
        for s in (1,-1):
            history=list(simulate(w,s,'G',70));data[f'{s},{d}']=history
            for j,row in enumerate(history):files.append([w,d,s,j,*row.values()])
            if s==-1:
                for i,j in enumerate(range(24)):
                    r=history[j];v=history[j+1]
                    assert v['A3']-r['A3']==r['q13']-r['q31']
                    assert r['A3']+r['B3']==2
                for centre,left,right,target in [(1,0,5,0),(10,5,14,2*d),(17,14,24,-2*d)]:
                    block=history[left:right];area=sum(row['A3']-1 for row in block)
                    assert area==target
                    r=history[centre]
                    assert r['A3']==1+(target>0)-(target<0)
                    areas.append([d,centre,r['A3'],r['B3'],area])
    write('display','word d sign j '+' '.join(history[0]),files)
    write('area','d first_split A3 B3 area',areas)
    Path('out/panel.json').write_text(json.dumps(data,separators=(',',':'))+'\n')
    print('trit sample',areas)
if __name__=='__main__':summary();panel()
