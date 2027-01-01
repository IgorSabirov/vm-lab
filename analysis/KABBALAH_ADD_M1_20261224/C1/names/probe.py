"""Named C1. Observation after integral steps; atom renamings act on a common infinite alphabet."""
from pathlib import Path
import csv, sys
def child(n,d):
    if n[0]=='J': return n[1+d]
    return ('LR'[d],n)
def pair(x,y):
    if x[0]=='L' and y[0]=='R' and x[1]==y[1]: return x[1]
    return ('J',x,y)
def initial(w):
    return [(('A',i),i if int(c)&1 else None,i if int(c)&2 else None) for i,c in enumerate(w)]
def bits(v):return int(v[1]!=None)+2*int(v[2]!=None)
def I(s):
    result=[]
    for i,(n,a,b) in enumerate(s):
        q=s[(i+1)%len(s)]
        if a!=None and b!=None:
            result.extend([(child(n,0),a,None),(child(n,1),None,b)])
        elif bits(s[i])==1 and bits(q)==2:
            result.append((pair(n,q[0]),a,q[2]))
        elif bits(s[i])==2 and bits(s[i-1])==1:
            continue
        else:result.append((n,a,b))
    return result
def Q(s):
    return [(pair(child(prev[0],1),child(cur[0],0)),cur[1],prev[2])
            for prev,cur in zip(s[-1:]+s[:-1],s)]
def rename(n,book):
    if n[0]=='A':
        return ('A',book.setdefault(n[1],len(book)))
    return (n[0],*(rename(v,book) for v in n[1:]))
def expr(n):
    if n[0]=='A':return str(n[1])
    if n[0]=='J':return '('+expr(n[1])+','+expr(n[2])+')'
    return n[0]+expr(n[1])
def probe(w,steps):
    s=initial(w)
    book={}
    partners={}
    expected=[sorted(p[j] for p in s if p[j]!=None) for j in (1,2)]
    trace=[]
    for t in range(steps+1):
        assert all(sorted(p[j] for p in s if p[j]!=None)==expected[j-1] for j in (1,2))
        n,a,b=next(v for v in s if v[1]==1)
        trace.append(dict(t=t,mask=1+2*(b!=None),partner_b=b,partner_history=partners.setdefault(b,len(partners)) if b!=None else None,current=expr(n),
                          local=expr(rename(n,{})),prefix_increment=expr(rename(n,book)),
                          atoms_seen=dict(book),size=len(s)))
        s=Q(I(s))
    return trace
if __name__=='__main__':
    xs,ys=(probe(w,24) for w in ['2330','23302330'])
    for k,want in [('local',None),('prefix_increment',10),('mask',None),('partner_history',5)]:
        first=next((x['t'] for x,y in zip(xs,ys) if x[k]!=y[k]),None)
        print(k,first)
        assert first==want
    assert xs[10]['current']=='(RRR1,LLL2)' and ys[10]['current']=='(RRR5,LLL6)'
    for x,y in zip(xs,ys):
        if x['t']<13: print(x['t'],x['current'],y['current'],x['partner_b'],y['partner_b'])
    target=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name('trace.csv')
    with target.open('w',newline='') as f:
        wr=csv.DictWriter(f,fieldnames=['word',*xs[0]])
        wr.writeheader()
        for w,rows in [('2330',xs),('23302330',ys)]:
            for r in rows:wr.writerow({'word':w,**r})
