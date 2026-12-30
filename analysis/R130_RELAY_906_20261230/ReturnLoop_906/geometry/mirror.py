from verify import *
def first(w,g,seen):
 if not balanced(w):yield 'exit',g,seen+[w];return
 if seen:
   co=[c for c,x in w if c&5 and c&10]
   if 3 in co or 15 in co or 12 in co or len(co)>=3:
      yield 'forbidden',g,seen+[w];return
   if co:
      assert sorted(co)==[7,11]
      raise AssertionError((fmt(seen[0]),sampleD(4,g),fmt(w)))
 assert len(seen)<20
 for z,h in nexts(w,g,1):yield from first(z,h,seen+[w])
def scan():
 for v in permutations((7,4,8)):
    a=band((11,)+v)
    x=(0,)*5;p={}
    for m,d in a:
       p[m]=x;x=add(add(x,d),1)
    cond=ex(sub(add(p[4],p[8]),p[7]))+'!=0'
    cnt=Counter();total=None
    for verdict,g,path in first(a,(cond,),[]):
       reg=make(4,g)
       if total:
          assert disjoint(total,reg)==1
          total=union(total,reg)
       else:total=reg
       assert total
       cnt[verdict]+=1;cnt['depth']=max(cnt['depth'],len(path)-1)
       checkpath(path,1,sampleD(4,g))
    target=make(4,(cond,));assert equal(total,target)==1;free(total);free(target)
    print(fmt(a),cnt,flush=True)
if __name__=='__main__':scan()
