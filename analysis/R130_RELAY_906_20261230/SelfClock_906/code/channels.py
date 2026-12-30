from mirror import *
if __name__=='__main__':
    with (Path(sys.argv[1])/'pair_channels.csv').open('w')as o:
        r=csv.writer(o,lineterminator='\n')
        r.writerow('word sign A0B2 A1B0 A2B1'.split())
        for w in words:
            for s in (1,-1):
                u=dense.parse(w);l=[]
                for j in range(8):
                    y,u=dense.step(u,s);l.append({(i,j)for i,j,*_ in marks(y,s)})
                r.writerow([w,s,*[''.join(str(int(p in m))for m in l)for p in [(0,2),(1,0),(2,1)]]])
