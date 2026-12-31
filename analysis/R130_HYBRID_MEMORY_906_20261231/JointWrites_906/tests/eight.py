"""Find an orbit on which the strict test first succeeds at eight writes."""
exec(open('tests/third.py').read().split('counts=Counter();examples=')[0])
from collections import defaultdict
for label in ['actual','both']:
    minima=defaultdict(list)
    for r in rows('allcol/'+label+'_paths.csv'):
        if int(r['minimum_delayed'])>0: minima[r['orbit']].append(int(r['minimum_delayed']))
    targets={k for k,v in minima.items() if min(v)==8}
    print(label,len(minima),'orbits, of these min 8:',len(targets))
    best=[]
    for r in rows('allcol/'+label+'_paths.csv'):
        if r['minimum_delayed']!='8' or r['orbit'] not in targets:continue
        a=r['orbit'];u,startk,edits,length=changes(a,r['path_preI'])
        if length-max(i for i,_,_ in edits)==1:continue
        assert len(edits)==8
        best.append((length,startk,a,edits,u))
    assert set(r[2] for r in best)==targets
    length,startk,a,edits,u=min(best)
    print(a,'path starting at preI',startk,word(u))
    base=z=u
    for j in range(length):
        v=I(z)[0]
        patch=[tag for i,tag,p in edits if i==j]
        assert I(base)[1]==I(z)[1] and E(z)==E(base)
        for t in patch:
            print('k',startk+j+1,t,locate(v,t),'natural',locate(L(v,-1),t),'forced',FREE[locate(v,t)[0]])
            if label=='both':
                b=I(base)[0]
                assert (locate(b,t)[0]==3)!=(locate(L(b,-1),t)[0]==3)
        z=after(z,patch);base=after(base)
    print('first difference k',startk+length,word(base),word(z),names(I(base)[1]),'vs',names(I(z)[1]),'E',E(base),E(z))
    assert I(base)[1]!=I(z)[1]
    roots=canonical(word(base)),canonical(word(z))
    ticks=[]
    for h in range(72):
        assert E(base)==E(z)
        ticks.append(str(E(base)));z=after(z);base=after(base)
    assert (canonical(word(base)),canonical(word(z)))==roots
    print('clock',''.join(ticks))
