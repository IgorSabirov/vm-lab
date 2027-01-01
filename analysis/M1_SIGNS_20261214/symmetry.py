"""Do not insert exact zero for odd masks; check by summing both sides of the integral."""
from core import *
def run():
    odd=masks[sizes%2==1];rows=[]
    for k in [str(t) for t in targets]+['360.0']:
        C,R,_=at(k)
        for b in [True,False]:
            if not b:
                C=np.diag(np.exp(-1j*omega*float(k)));R=np.eye(7)
            for h in odd:
                s=sets[h];m=len(s)
                X,Y=nodes(m,4)
                # restore omitted negative half using parity of the product of denominators
                X=np.vstack([-X[::-1],X]);Y=np.r_[-Y[::-1],Y]
                r=X@C[s]
                y=Y*np.exp(-.5*np.sum((X@(R[np.ix_(s,s)]-np.eye(m)))*X,axis=1))
                for pair,u in zip(pairs,us):
                    f=np.prod(r[:,u>0].conj(),axis=1)*np.prod(r[:,u<0],axis=1)
                    D=(np.sqrt(2/np.pi)/1j)**m*(y@(2*f.imag))
                    rows.append(dict(t=k,pair=pair,sites=sites[h],board=b,m=m,residual=abs(D)))
    save(rows,'odd_check')
    print(len(rows),max(q['residual'] for q in rows))
    # Independent inversion of the shifted one-bit half-line response
    from scipy.integrate import quad
    from scipy.special import eval_hermitenorm,roots_hermitenorm
    h=roots_hermitenorm(6)[0][3]
    def func(z):
        return np.exp(-z*z/2)/np.sqrt(2*np.pi)*eval_hermitenorm(6,z)
    val=quad(func,h,np.inf,epsabs=1e-13)[0]
    q=pd.read_csv(out/'alternative.csv',float_precision='round_trip')
    rows=[]
    for name in pairs:
        p=q[(q.pair==name)&(q.stage=='archive')]
        row=p.loc[p.D_shift.abs().idxmax()];i=int(row.site)-1;u=us[pairs.index(name)]
        c=at(str(row.t))[0][i]
        v=-4*val*(c[u>0].conj().prod()*c[u<0].prod()).imag
        rows.append(dict(pair=name,t=row.t,site=i+1,threshold=h,shifted_D=row.D_shift,integral=v,err=abs(v-row.D_shift)))
    save(rows,'shift_check')
    print(pd.DataFrame(rows).to_string(index=False))
if __name__=='__main__':run()
