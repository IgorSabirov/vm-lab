from pathlib import Path
import numpy as np,pandas as pd,sys
p=Path(sys.argv[1]).resolve();r=p/'results'
def read(tag):return pd.read_csv(r/(tag+'.csv'),float_precision='round_trip')
df=read('differences');z=df.query("N==8192 and test=='main'").reset_index(drop=True)
assert len(z)==64 and z.tick.tolist()==list(range(7,71))
assert abs(z.delta_P_ns[0])<.01 and 260<z.delta_P_ns[1]<265
assert z.b_AC.sum()==1 and z.b_CA.sum()==0
assert abs(df.query("test=='root'").delta_P_ns.iloc[0])<.001
assert abs(df.query("N==4096 and test=='main'").delta_P_ns.iloc[1]-z.delta_P_ns.iloc[1])<.01
assert read('cross').err_ns.abs().max()<.01
assert read('ticks').error.abs().max()<1.e-13
assert read('energy').diff_balance.abs().max()<1.e-13
assert abs(read('factors').query("N==8192").mean_ns.sum()-z.delta_P_ns.iloc[1])<.0001
assert read('noise').above0.iloc[1]==256
assert (np.abs(read('noise_initial').timeMargin)/read('noise_initial').sd_T).min()>4
assert 9750<read('fold_dop').g.iloc[0]<9760
assert read('periodic').query('a==.25').min_signed_margin.min()>0
assert read('kernel_check').error_ns.abs().max()<.001
assert (read('window').tau_half.between(.24,.25)).all()
for c in 'AC':
 assert (p/f'waves/2048{c}.incident').read_bytes()==(p/f'waves/2048{c}deep.incident').read_bytes()
print('Verified',z.delta_P_ns.tolist()[:3],z.delta_P_ns.iloc[-1])
