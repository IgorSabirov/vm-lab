"""Common probe or common echo split. All probabilities from original Echo."""
from mix import one, write, vectors, e, c, F, I, itertools, ProcessPoolExecutor, np
ec={(r['word'],int(r['cut']),int(r['sign']),int(r['j']),int(r['k'])):r for r in e.read('../results/echo_split.csv')}
ref=c.full()
def plans(w,s,name):
    v=vectors(w,s,name)['pre']
    if name=='MH':return dict(pre=v,window=v)
    group=[]
    choices=[(n,0,F(1,8))for n in range(1,9)] if name=='real_minus' else [(j,n-j,F(1,7*(n-1)))for n in range(2,9) for j in range(1,n)]
    for j,k,prob in choices:
        a=[]
        for i in I:
            p=ref[w,i,s,'minus',j][0] if not k else F(ec[w,i,s,j,k]['p_echo' if name=='echo_ab' else 'p_q'])
            r=abs(p-ref[w,i,s,'S',j+k][0])
            a.append(c.E[w,s,i]*(1-r)+c.E[w,s,(i+s)%24]*r)
        group.append((str(j)+'_'+str(k),prob,tuple(a)))
    assert sum(a for k,a,u in group)==1
    assert all(sum(a*u[i]for k,a,u in group)==v[0][2][i]for i in I)
    return dict(pre=v,window=group)
def worker(job):return one(job,plans,False)
def main():
    jobs=list(itertools.product('AB',[1,-1],['L'],[1600,3200]))
    sets=[[]for _ in range(5)]
    with ProcessPoolExecutor(2) as pool:
        for x,y in zip(jobs,pool.map(worker,jobs)):
            print(x,len(y[0]),y[-1],flush=True)
            for target,part in zip(sets,y):target.extend(part)
    prefix='word sign table q '
    for target,cols,z in zip(('runs','plans','means','summary','events'),(
       'run '+prefix+'dose D5 Yp Li10 Neff Tstart_keV',
       prefix+'name method branch probability run',
       prefix+'name method D5 Yp Li10 bias_D bias_Y bias_Li mean_log_gap_D mean_log_gap_Y mean_log_gap_Li',
       prefix+'method case pre_D pre_Y pre_Li post_D post_Y post_Li delta_D delta_Y delta_Li mean_log_D mean_log_Y mean_log_Li same_distribution',
       'run age_s fraction T_keV'),sets):
        for row in z:
            if target in ('runs','events'):row[0]='W'+row[0]
            if target=='plans':row[-1]='W'+row[-1]
        write('window_'+target,cols,z)
if __name__=='__main__':main()
