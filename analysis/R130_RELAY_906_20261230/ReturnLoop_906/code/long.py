from shake import *
def get(item):
 w,s=item
 p,st=I.start(w,s)
 # Recognize candidate affine repeats using an exact repeating word of local
 # colours, interval parity, and order of marked carriers. Verify by prove.
 seen=defaultdict(list);series=[];t=0;codes=[];history=0
 for n in range(16000):
    base=st
    dt,st,ch=I.tick(st,p,s)
    bit=(base[2],tuple(sorted(range(6),key=base[1].__getitem__)),dt%2,tuple(ch))
    codes.append(bit)
    if n>=7:
        key=tuple(codes[-8:])
        for i in reversed(seen[key][-5:]):
            t0,z=series[i]
            if z==base:return [w,s,'cycle',0,t-t0,'0','','','','']
            if base[0]<=z[0]:continue
            size=n-i
            if size>8 and 2*size<=n and codes[i-size+1:i+1]!=codes[i+1:n+1]:continue
            if i>=12 and codes[i-12:i]!=codes[n-12:n]:continue
            try:r=dict(state=z,p=p,word=w,sign=s,**I.prove(z,base,size,p,s))
            except AssertionError:continue
            q,ar,br=stats(r)
            return [w,s,'growth',t0,size,r['kappa'],r['delta_L'],q[7],q[8],q[13]]
        seen[key].append(n)
    series.append((t,base));t+=dt
 return [w,s,'open','','','','','','','']
if __name__=='__main__':
 dest=Path(sys.argv[1]);rows=list(csv.reader(open(dest/'responses.csv')))
 longer=[(v[0],-1)for v in rows if v[2]=='open']
 with ProcessPoolExecutor(5)as pool:
  with open(dest/'long.csv','w')as f:
    writer=csv.writer(f,lineterminator='\n');writer.writerow(rows[0])
    for j,data in enumerate(pool.map(get,longer,chunksize=1)):
        writer.writerow(data);f.flush()
        if not j%25:print(j,data[2],flush=True)
