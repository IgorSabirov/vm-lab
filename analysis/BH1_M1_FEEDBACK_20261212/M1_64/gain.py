from model import *
import pandas as pd,multiprocessing as mp
from scipy.optimize import brentq
def test(job):
 c,a=job
 z=chain(1024,c,a=a,step=.00022)
 k=np.argmax(z[1:,6])+1
 return [c,a,a/at,z[k,6],k+6,''.join(str(int(x)) for x in z[:,7])]
if __name__=='__main__':
 with mp.Pool(4) as pool:
    rows=pool.map(test,[(c,a) for c in ('AC','CA') for a in np.linspace(0,.41,83)])
 df=pd.DataFrame(rows,columns='case a g max_D decision_tick word'.split())
 df.to_csv(root/'results/gain_scan.csv',index=False)
 R=[]
 for c in ('AC','CA'):
    first=df[(df.case==c)&(df.max_D>0)].iloc[0].a
    for n in (2048,8192):
        def near(a):
            z=chain(n,c,a=a,mode='forced',step=.00012)
            i=np.argmax(z[1:,6])+1
            return z[i,6],i+6
        turn=brentq(lambda a:near(a)[0],first-.005,first,xtol=1.e-10)
        R.append([c,n,turn,turn/at,near(turn)[1],near(turn-1e-6)[0],near(turn+1.e-6)[0]])
 print(R)
 pd.DataFrame(R,columns='case N a g tick Dbelow Dabove'.split()).to_csv(root/'results/first_switch.csv',index=False)
