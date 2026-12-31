from experiment import *
def calculate(f):
    root,b,j=f.stem.split('_')
    n=np.load('inputs/L'+root+'.npz')['n']
    e=np.eye(3)[np.argmin(abs(n))];e=e-n*(e@n);e=e/np.linalg.norm(e)
    y=np.load(f)['F'][-1]
    *_,ix,u=look(y)
    row=dict(root=root,b=b,j=j,allD=len(ix))
    for v,a in [('initial',n),('lateral',e)]:
        good=abs(u@a)>=np.cos(np.deg2rad(12));h=y[ix]@a
        z=good&(abs(h)<=.55)
        row[v]=z.sum();row[v+'_event']=int(z.sum()>=3)
        row[v+'_unrestricted']=good.sum();row[v+'_eventsAnywhere']=int(good.sum()>=3)
    return row
if __name__=='__main__':
    for s in sys.argv[1:]:
        W=[calculate(p) for p in sorted(Path('state',s).glob('*.npz'))]
        savecsv('results/lab_'+s+'.csv',W)
        for k in list(W[0])[3:]:print(s,k,[sum(r[k]for r in W if r['j']in l)for l in ['03','12']])
