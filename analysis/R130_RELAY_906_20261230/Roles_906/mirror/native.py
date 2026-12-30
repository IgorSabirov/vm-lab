"""Classify the native updates and the spacetime relation between two marked G orbits."""
from certify import formal, write, examples
from aliases import dense, marks
from induct import Aff, tick, mod
from pathlib import Path
from itertools import product
import json
if not __debug__:raise RuntimeError("requires enabled assertions")
L,R=examples[1]
words=(L,R)
pairs=[str(i)+str(j)for i,j in product(range(4),repeat=2)]
critical={'10','32'}
different={'00','10','20','31','32','33'}
oper=('3','C','12','84')
def F(m,s):return m if s>0 else {'3':'12','12':'3','C':'84','84':'C'}.get(m,m)
def delta(p):return 2*(int(p[1]=='0')-int(p[0]=='3'))
def M(p):return str(3-int(p[1]))+str(3-int(p[0]))
def swap(m):return format(((int(m,16)&5)<<1)+((int(m,16)&10)>>1),'X') if m not in oper else m
def packed(a,b):
    return format((a&1)+2*(a&2)+2*(b&1)+4*(b&2),'X')
def stages(x,s):
    n,pos,c=x
    front=1 if s>0 else 2
    res=[]
    for a in range(4):
        for b in range(4,8):
            p=str(a)+str(b-4)
            if pos[a]==pos[b]:
                res.append((p,packed(c[a],c[b])))
            elif c[a]==c[b] and c[a] in (1,2):
                l,r=(a,b) if c[a]==front else (b,a)
                if mod(pos[r]-pos[l],n)==1 and pos[a] not in pos[4:] and pos[b] not in pos[:4]:
                    res.append((p,'12' if c[a]==1 else '84'))
    return sorted(res)
def dense_stages(y):
    res=[]
    for k,(m,i,j)in enumerate(y):
        n,a,b=y[(k+1)%len(y)]
        if i!=None and j!=None:res.append((str(i)+str(j),format(m,'X')))
        if m==1 and n==2:res.append((str(i)+str(b),'12'))
        if m==8 and n==4:res.append((str(a)+str(j),'84'))
    return sorted(res)
def go(w,s):
    cert,_=formal(w,s)
    alpha=cert['anchor'];T=cert['tau'];V=cert['beta']
    x,y=cert['first_state'],cert['next_state']
    dx=[j-i for i,j in zip(x[1],y[1])]
    def family(z):return (Aff(z[0],cert['g']),tuple(Aff(i,j)for i,j in zip(z[1],dx)),z[2])
    z=family(x);dt=Aff(0);body=[]
    for i in range(cert['steps']):
        events=stages(z,s)
        du,nextz,c=tick(z,4,s)
        assert tuple(sum(m==q for p,m in events)for q in (('3','C','12','84')if s>0 else ('C','3','84','12')))==tuple(c)
        if events:body.append((dt.a,dt.b,events))
        z=nextz;dt+=du
    assert z==family(y)and (dt.a,dt.b)==(T,V)
    prefix=[];st=dense.parse(w);direct={}
    for j in range(alpha+4*T+6*V):
        y,v=dense.step(st,s)
        raw=dense_stages(y);trans=dense_stages(st if s>0 else v)
        assert sorted((p,F(m,s))for p,m in raw)==trans
        assert set((str(i)+str(b))for i,b,*_ in marks(y,s))==set(p for p,m in trans if m not in ('C','12'))
        assert sum((m in ('3','C'))-(m in ('12','84')) for p,m in raw)==len(v)-len(st)
        if raw:
            direct[j]=raw
            if j<alpha:prefix.append((j,0,raw))
        st=v
    for k in range(4):
        k0=alpha+T*k+V*k*(k-1)//2
        assert {j-k0:q for j,q in direct.items()if k0<=j<k0+T+k*V}=={a+k*b:q for a,b,q in body}
    return prefix,body,cert
def main():
    summary=[];rows=[];action=[];blocks={};by_pair={};features={}
    for w,s in product(words,(1,-1)):
        prefix,body,c=go(w,s);blocks[w+str(s)]=c
        sequence=prefix+body
        for kind,seq in [('prefix',prefix),('block',body)]:
            for a,b,events in seq:
                j=a+(c['anchor'] if kind=='block' else 0)
                act=[(p,m)for p,m in events if m in oper]
                if act:action.append([w,s,kind,j,b,len(act),' '.join(p+'='+m for p,m in act)])
                for p,m in events:
                    physical=F(m,s)
                    rows.append([w,s,kind,j,b,p,m,physical,int(physical not in ('C','12')),int(m in oper)])
                    t=j if s>0 else -1-j
                    by_pair.setdefault((w,p),[]).append((kind,s if kind=='block' else 0,t,s*b,physical))
        I={p for a,b,r in sequence for p,m in r if m in oper}
        assert I==({'01','03','10','12','21','23','30','32'} if s>0 else {'01','03','10','21','23','32'})
        assert I&different==critical
        first=next((j,[(p,m)for p,m in r if m in oper])for j,b,r in prefix if any(m in oper for _,m in r))
        assert first==((1,[('32' if w==L else '10','84')])if s>0 else (0,[('10'if w==L else '32','C')]))
        assert {m for a,b,r in sequence for p,m in r if p in ('02','20')}==({'B'}if s>0 else {'D'})
        if s>0:
            assert [(a,p)for a,b,r in sequence for p,m in r if m=='84']==[(1,first[1][0][0])]
        else:
            delays=[];follows=set()
            for k,seq in enumerate([prefix,body]):
                for a,b,r in seq:
                    for p,m in r:
                        if m=='3':delays.append((k,a,b,p))
                        if m=='C':follows.add((k,a,b,p))
            assert {p for _,_,_,p in delays}==critical
            assert all((k,a+1,b,p)in follows for k,a,b,p in delays)
        summary.append([w,s,*first[1][0],first[0],c['anchor'],c['steps'],c['tau'],c['beta'],c['g'],c['kappa']])
    for p in pairs:
        d=delta(p);x=by_pair[L,p];y=by_pair[R,p]
        assert sorted((kind,s,t+d,b,m)for kind,s,t,b,m in x)==sorted(y),p
        assert sorted((kind,s,t,b,swap(m))for kind,s,t,b,m in x)==sorted(by_pair[R,M(p)]),p
        assert (d!=0)==(p in different)
        active=any(m in oper for *_,m in x)
        assert active==(p in {'01','03','10','12','21','23','30','32'})
        features[p]=[p,M(p),d,int(active),' '.join(sorted({m for *_,m in x}))]
    for w in words:
        active={p for p in pairs if all(m in oper for *_,m in by_pair[w,p]if m not in ('C','12'))}
        assert active==critical
        for p in critical:
            assert all(m in oper for *_,m in by_pair[w,p])
            for s in (1,-1):
                assert sum(sign==s and m not in ('C','12') for kind,sign,t,v,m in by_pair[w,p])==1
        shift=2 if w==L else -2
        assert sorted((a,s,u+shift,b,m)for a,s,u,b,m in by_pair[w,'10'])==sorted(by_pair[w,'32'])
    write('stages','word sign zone j0 slope pair directed_I_input physical_I_input E acts',rows)
    write('actions','word sign zone j0 slope amount native_actions',action)
    write('pairs','pair mirror right_minus_left participates_I physical_inputs',features.values())
    write('summary','word sign first_pair operation first_j anchor transitions duration slope growth kappa',summary)
    Path('blocks.json').write_text(json.dumps(blocks,separators=(',',':'))+'\n')
    print(len(rows),'entries,',len(action),'nonempty action times,',len(pairs),'verified physical shifts')
if __name__=='__main__':main()
