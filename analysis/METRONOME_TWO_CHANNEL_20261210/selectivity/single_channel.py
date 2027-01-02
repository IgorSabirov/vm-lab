"""One mechanical transmission path. Replay exactly the short reference packet at two orbit phases."""
from ctypes import CDLL,c_double,c_int
import csv
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from spectrum import get,root,p,ptr
from floquet import shoot,scale
from engine import run,crossings
lib=CDLL(str(root/'translation.so'))
lib.packet.argtypes=[ptr,c_double,c_double,c_int,c_int,c_double,c_double,c_double]
def main(coast_steps=9600):
    mod=get(70,768,38400,.001)
    guess=np.r_[mod.hist[0]/scale,mod.P]
    orbit,info=shoot(guess,.07,19200,mask=4)
    start=orbit[:-1]*scale;P=orbit[-1];applied_period=mod.P
    f=(5-1/52)/applied_period
    def trial(task):
        fraction,amp=task
        final=[]
        for sign in (-1,1):
            state=run(start,.07,P*fraction,P/19200,mask=4,stride=19200)[2]
            lib.packet(p(state),.07,applied_period,26,19200,f,sign*amp,0.)
            records=[];last=0
            for after in (350,600):
                state=run(state,.07,(after-last)*P,P/coast_steps,mask=4,stride=coast_steps)[2]
                t,Y,state=run(state,.07,4*P,P/coast_steps,mask=4,stride=8)
                records.append(np.array([crossings(t,Y[:,3+j])[:3] for j in range(3)]))
                last=after+4
            final.append(np.array(records))
        advances=1e6*(final[0]-final[1])/(2*amp)
        return [dict(radius=70,mask=4,clock_Hz=1/P,input_Hz=f,start_fraction=fraction,
                     packet_s=26*applied_period,peak_uNm=amp,wait_cycles=wait,
                     time_advance_us_per_uNm=arr.mean(),spread=np.ptp(arr)) for wait,arr in zip((350,600),advances)]
    with ThreadPoolExecutor(4) as pool, (root/'data'/('single_channel.csv' if coast_steps==9600 else 'single_channel_refined.csv')).open('w') as stream:
        writer=None
        for rows in pool.map(trial,[(a,b) for a in (0.,.5) for b in (.025,.05)]):
            if writer is None:writer=csv.DictWriter(stream,fieldnames=rows[0]);writer.writeheader()
            writer.writerows(rows);stream.flush()
if __name__=='__main__':main()
