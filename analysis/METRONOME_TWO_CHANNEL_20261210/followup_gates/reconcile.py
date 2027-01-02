"""Compare newly reconstructed joint cells and label the two observation windows."""
from pathlib import Path
import pandas as pd

base = Path(__file__).resolve().parent / 'results'
direct = pd.read_csv(base / 'current_replay.csv')
old = pd.read_csv(base / 'hazard_geometry.csv')
old['fail_next'] = old.words.where(old.obstruction_mask != 0, 0)
old = old.rename(columns={'P':'current_P','P0':'initial_P','words':'at_risk'})
keys = ['t','current_P','initial_P']
counts = ['at_risk','fail_next']
pd.testing.assert_frame_equal(direct.set_index(keys)[counts].sort_index(),
                              old.groupby(keys)[counts].sum().sort_index())
rows = []
for lo,hi in ((0,0),(1,49),(0,49)):
    block = direct[direct.t.between(lo,hi)]
    for field in ('current_P','initial_P'):
        grouping = block[field].clip(upper=2)
        data = block.groupby(grouping)[counts].sum().reindex([0,1,2],fill_value=0)
        for group,(n,d) in data.iterrows():
            rows.append(dict(t_first=lo,t_last=hi,classifier=field,
                             group=['0','1','>1'][group],at_risk=n,fail_next=d,
                             risk_pct=100*d/n if n else None))
pd.DataFrame(rows).to_csv(base/'window_ledger.csv',index=False)
print('Matched all',len(direct),'joint cells for current P and initial P; exposures and deaths:',
      *direct[counts].sum())
