from pathlib import Path
import numpy as np,pandas as pd
from scipy.optimize import brentq
base=Path(__file__).resolve().parent
raw=pd.read_csv(base/'src/hazard_counts.csv')
x=raw[raw.P>0].copy()
x['group']=np.where(x.P==1,'one','many')
a=x.groupby(['t','group'])[['at_risk','fail_next']].sum().unstack().fillna(0)
o=pd.DataFrame(index=a.index)
for g in ['one','many']:
    o['n_'+g]=a['at_risk',g].astype(int)
    o['d_'+g]=a['fail_next',g].astype(int)
    o['risk_'+g]=o['d_'+g]/o['n_'+g]
o['RR']=o.risk_many/o.risk_one
# If both groups share the same baseline within each tick and the risk ratio is r,
# the expected counts allocate the total in proportion to the weighted risk sets.
def expected(rows,r):
    return (rows.d_one+rows.d_many)*r*rows.n_many/(rows.n_one+r*rows.n_many)
o['expected_many_at_RR5']=expected(o,5)
o.to_csv(base/'results/hazard_by_tick.csv')
out=[]
for label,v in [('all',o),('1_to_49',o[o.index>=1]),('0_to_4',o[o.index<5]),('5_to_49',o[o.index>=5]),('1_to_4',o[(o.index>=1)&(o.index<5)])]:
    n0,n1,d0,d1=v[['n_one','n_many','d_one','d_many']].sum()
    N=v.n_one+v.n_many
    # Mantel-Haenszel common risk ratio, not a ratio of pooled odds.
    mh=(v.d_many*v.n_one/N).sum()/(v.d_one*v.n_many/N).sum()
    rr=brentq(lambda r:expected(v,r).sum()-d1,1e-10,1e6)
    out.append(dict(period=label,n_one=n0,n_many=n1,d_one=d0,d_many=d1,raw_rr=(d1/n1)/(d0/n0),MH_RR=mh,
                    fitted_common_mean_ratio=rr,expected_many_RR5=expected(v,5).sum(),expected_many_RR1=expected(v,1).sum()))
pd.DataFrame(out).to_csv(base/'results/strata.csv',index=False)
d=pd.read_csv(base/'src/degrees.csv.gz');q=pd.read_csv(base/'src/free_certificates.csv')
np.savetxt(base/'src/initial_P.tsv', d.free_plus_in.to_numpy(), fmt='%d')
assert np.array_equal(d.word_hex.map(lambda s:int(s,16)),q.word)
s=pd.DataFrame({'P0':d.free_plus_in,'failure':q.first_block})
s['group']=np.select([s.P0==0,s.P0==1],['0','1'],default='>1')
parts=[]
for t in [0,1,2,5,10,20]:
    alive=s[(s.failure==0)|(s.failure>t)]
    for grp,v in alive.groupby('group'):
        parts.append(dict(t=t,P0=grp,at_risk=len(v),fail_by_50=(v.failure>0).sum(),risk=(v.failure>0).mean()))
pd.DataFrame(parts).to_csv(base/'results/initial_hazard.csv',index=False)
print(pd.DataFrame(out).to_string(index=False))
print(o.iloc[:11].to_string())
