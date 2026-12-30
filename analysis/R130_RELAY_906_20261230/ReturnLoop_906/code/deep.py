from shake import *
def search(w):
 p,z=I.start(w,-1)
 seen=defaultdict(list);series=[];path=[];h=0;t=0;checks=0
 for n in range(36000):
    base=z;dt,z,ch=I.tick(z,p,-1)
    v=dt%2+2*(sum(x*3**i for i,x in enumerate(base[2]))+729*sum(x*4**i for i,x in enumerate(ch)))
    h=((h*1000003+v)&((1<<64)-1))
    path.append(v)
    if n>=128:
        key=(h-series[n-128][2]*pow(1000003,128,2**64))%(2**64)
        for i in reversed(seen[key][-3:]):
            t0,m,_=series[i]
            if m[0]>=base[0] or m[2]!=base[2]:continue
            if path[max(0,i-512):i]!=path[n-min(i,512):n]:continue
            dd=n-i
            if n>2*dd and path[i-dd:i]!=path[n-dd:n]:continue
            if n<2*dd and i<512 and path[i-min(i,128):i]!=path[n-min(i,128):n]:continue
            if n<2*dd and i>=512 and path[:i]!=path[n-i:n]:continue
            checks+=1
            try:r=dict(state=m,p=p,word=w,sign=-1,**I.prove(m,base,dd,p,-1))
            except AssertionError:continue
            q,ar,br=stats(r)
            return [w,-1,'growth',t0,dd,r['kappa'],r['delta_L'],q[7],q[8],q[13]]
        seen[key].append(n)
    series.append((t,base,h));t+=dt
 return [w,-1,'open','','','','','','','']
if __name__=='__main__':
 dest=Path(sys.argv[1])
 rows=list(csv.reader(open(dest/'long.csv')))
 words=sorted({r[0] for r in rows if r[2]=='open'}|{r['canonical']for r in csv.DictReader(open(dest/'rename.csv'))if r['status']=='open'})
 with ProcessPoolExecutor(5)as pool:
  with open(dest/'deep.csv','w')as f:
    writer=csv.writer(f,lineterminator='\n');writer.writerow(rows[0])
    for j,data in enumerate(pool.map(search,words,chunksize=1)):
        writer.writerow(data);f.flush()
        if not j%5:print(j,data,flush=True)
