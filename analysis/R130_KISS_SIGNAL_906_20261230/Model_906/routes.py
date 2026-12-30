"""Separate an observed input-output map from playback of individual paths."""
from memory import *
from echo import central,apply,view
def test():
    rows=[]
    for s,h,target in ((-1,23,'231'),(1,26,'312')):
        rep=0;acc=Counter();pattern=Counter()
        for w in map(''.join,itertools.product('679BDEF',repeat=2)):
            z=start(w); co=split(z)[1]
            maps={j:'123'for j in central};track={j:'' for j in central}
            for t in range(h):
                u=D.Q(D.I(z),1) if s>0 else z
                for m,a,b in u:
                    for j in (a,6+b if b!=None else None):
                        if j not in maps:continue
                        hit=a!=None and b!=None
                        rho=('231'if s>0 else '312') if hit else '213'
                        track[j]+=str(int(hit))
                        maps[j]=apply(rho,maps[j])
                z=go(z,s)
            assert all(len(track[j])==h and int(maps[j][co[j]-1])==split(z)[1][j]for j in maps)
            rep+=int(all(v==target for v in maps.values()))
            pattern.update(maps.values())
            for j in central:
                seq=''
                for c in (1,2,3):
                    y=paint(start(w),j,c)
                    legal=text(y)[2]in '679BDEF'and text(y)[6]in '679BDEF'
                    for _ in range(h):y=go(y,s)
                    obs=split(y)[1][j]
                    seq+=str(obs)
                    acc[legal,obs==int(target[c-1])]+=1
                rows.append(dict(t=s*h,w=w,carrier=tags([j]),initial=co[j],observed=split(z)[1][j],
                            contact_series=track[j],frozen=maps[j],rerun3=seq,reference=target))
        print(s*h,'frozen',pattern,'all four',rep,'actual reruns (legal, agrees)',acc)
    save('routes',rows)
def more():
    rows=[]
    for s,h,target in ((-1,23,'231'),(1,26,'312')):
        for w in map(''.join,itertools.product('3679BCDEF',repeat=2)):
            z=start(w);original=view(split(z)[1])
            for _ in range(h):z=go(z,s)
            result=view(split(z)[1])
            bad=sum(v in '3C'for v in w)
            rows.append(dict(t=s*h,w=w,divisible_centres=bad,initial=original,actual=result,
                             expected=apply(target,original),match=int(apply(target,original)==result)))
    assert [r['w'] for r in rows if r['t']==-23 and r['match'] and r['divisible_centres']]==['33']
    save('extended81',rows)
if __name__=='__main__':test();more()
