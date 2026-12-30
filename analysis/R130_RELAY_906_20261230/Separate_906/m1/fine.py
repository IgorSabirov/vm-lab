from all36 import *
accurate=make(True)
def refined(row):
    R,k,s,w,c=row
    vel=np.array([{'1':1,'2':-1,'3':0}[x]for x in c[:3]+'1'+c[3:]])*speed
    return [R,k,s,w,c,accurate(R,k,vel,0,s),canonical(w)]
if __name__=='__main__':
    dest=Path(sys.argv[1])
    reps={canonical(w):w for w in allwords()}
    runs=[(1,'flat',s,w,colors(w))for s in (1,-1)for w in reps.values()]
    with (dest/'fine.csv').open('w')as q, ProcessPoolExecutor(max_workers=4) as pool:
        wr=csv.writer(q,lineterminator='\n');wr.writerow('radius support ray seed colors fine_s orbit'.split())
        for row in pool.map(refined,runs):
            wr.writerow(row);q.flush()
