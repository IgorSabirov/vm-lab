from common import *
prev={v:w for w,v in nxt.items()}
# From a post-transport output recover eligible coordinates of the previous meeting.
# On L^-1, replacing by free toggles the low bit iff the high bit of the result is 1.
@memo(None)
def alternatives(w):
    z,e,ops=step(w)
    eligible=[]
    for j,c in enumerate(z):
        a,b=c&5,z[(j-1)%len(z)]&10
        if a and b:
            if a&4:eligible.append((j,1))
            if b&8:eligible.append(((j-1)%len(z),2))
    ans=[]
    for t in range(1<<len(eligible)):
        v=bytearray(z)
        for k,(i,h) in enumerate(eligible):
            if (t>>k)&1:v[i]^=h
        ans.append((bytes(v),t.bit_count()))
    return ans
@memo(None)
def start_fresh(x,k):
    for j in range(k):x=prev[x]
    states={x:0}
    for t in range(k):
        res={};v,e,op=step(x)
        for y,cost in states.items():
            w,u,p=step(y)
            if p!=op or e!=u:continue
            for z,c in alternatives(y):res[z]=min(res.get(z,100),cost+c)
        states=res;x=v
    return {norm(z):min(c for c in cc) for z,cc in grouped(states,x).items()}
def grouped(states,x):
    good=C.defaultdict(list)
    for z,cost in states.items():
        if step(z)[2]!=step(x)[2]:good[norm(z)].append(cost)
    return good
counter=C.Counter();rows=[];selected=[]
refs=C.defaultdict(list)
for i,x,y,b,p in items:refs[y,x].append(i)
for r in read(out/'journal.csv'):
    i=int(r['row']);k=int(r['observed_steps']);x=word(r['X']);y=word(r['Y'])
    if i in (13460,13511,21381):
        selected.append([i,r['minimum'],encode(x),clean[x],signed(d[x][:11]),display(step(x)[2]),display(step(y)[2])])
    if r['clean_filter']=='1':continue
    opts=[z for z in byY[y] if om[z][:k]==om[x][:k]]
    assert x in opts and len(opts)==2
    t=next(z for z in opts if z!=x)
    u=start_fresh(x,k).get(y,-1);v=start_fresh(t,k).get(y,-1)
    assert u==int(r['minimum'])
    counter[v>=0]+=1
    rows.append([i,k,encode(y),encode(x),encode(t),u,v,' '.join(map(str,refs[y,t]))])
write('alternatives.csv','row steps Y X Z cost_X_same_window cost_Z_same_window other_rows',rows)
write('three.csv','row cost X orbit past11 target_action live_action',selected)
print(counter,flush=True)
