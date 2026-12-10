"""Four pulse pairs, one mechanical history. A tick is a right relay switch."""
import json
import os
import platform
import sys
import time
from collections import Counter
from fractions import Fraction
from itertools import product
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
RELAY = HERE.parent / 'relay_slip'
sys.path.insert(0, str(RELAY))
from experiment import advance
from threshold import orbit, state

sys.path.insert(0, str(HERE.parents[2] / 'BH1_YANG_MILLS_COMPARISON_20261119'))
from check_r131_r134_sector import WORDS

PH = 0.28
DELAY = 0.01965
WIDTH = 1/16
TAIL = 750
STEPS = (0.025, 0.0125)
OUT = HERE / 'output'
INPUTS = [''.join(x) for x in product('12', repeat=4)]
BITS = [''.join(x) for x in product('01', repeat=4)]


def circle(x):
    return (x + 0.5) % 1 - 0.5


class OrbitChart:
    """Velocity is monotone between relay switches on the reference limit cycle."""
    def __init__(self):
        table = pd.read_csv(RELAY/'data/rail.csv')
        self.branches = {}
        for direction in (-1, 1):
            # Include both endpoint limits. Position and velocity are continuous at a switch.
            left = 0.0 if direction == -1 else 0.5
            phase = table.phase.to_numpy()
            x = (phase-left) % 1
            use = x <= 0.5
            part = table.loc[use, ['vB','qB']].copy()
            part['turn'] = x[use]+left
            part = part.sort_values('vB')
            assert np.all(np.diff(part.vB)>0)
            assert np.all(direction*np.diff(part.turn)>0)
            self.branches[direction] = part.to_numpy()

    def read(self, pos, vel, direction):
        v, q, turns = self.branches[direction].T
        phase = np.interp(vel, v, turns)
        return phase % 1, pos-np.interp(vel,v,q), max(v[0]-vel,vel-v[-1],0.0)


def evolve(y, signs, duration, h):
    return advance(y, signs, 1, 0, duration, h)


def kick(y, dv):
    y[0] += dv
    y[5:8] -= dv


class Track:
    def __init__(self, h):
        self.h = h
        self.period = orbit(h)[2]
        self.y, self.signs = state(PH, DELAY, h)
        self.t = 0.
        # Alignment of tick counts before preparation; earlier events are only used
        # to interpolate before the first subsequent tick. Both right ticks have index 0.
        self.events = [[-(PH-DELAY)*self.period], [-PH*self.period]]

    def until(self, t):
        self.y, self.signs, ev = evolve(self.y, self.signs, t-self.t, self.h)
        for previous, new in zip(self.events, (ev[0],ev[2])):
            previous.extend(self.t+new)
        self.t = t


def tick_phase(t, events):
    ticks = np.asarray(events)
    assert ticks[0] <= t < ticks[-1]
    return np.interp(t,ticks,np.arange(len(ticks)))


def lag_at(t, events):
    return tick_phase(t,events[1])-tick_phase(t,events[0])


def read_state(track, chart):
    y, s = track.y, track.signs
    pf, qf, vf = chart.read(y[2],y[5],s[0])
    pg, qg, vg = chart.read(y[4],y[7],s[2])
    return dict(chart_lag=circle(pg-pf), off_orbit_q_focal=qf,off_orbit_q_group=qg,
                outside_speed=max(vf,vg), rail_v=y[0],q_focal=y[2],q_group=y[4],
                v_focal=y[5],v_group=y[7], sign_focal=s[0],sign_group=s[2])


def settled(events, end, period):
    times = end + np.arange(-26,-2,0.5)*period
    vals = np.array([lag_at(t,events) for t in times])
    loss = int(np.rint(np.median(vals)))
    err = float(np.max(np.abs(vals-loss)))
    if err>=.0008 or loss not in (0,1):
        raise ValueError(('unsettled winding',loss,err))
    return loss,err


def release(track):
    # Diagnostic free continuation of this prefix. No state is fed back into Track.
    end=track.t+TAIL*track.period
    _,_,ev=evolve(track.y,track.signs,TAIL*track.period,track.h)
    traces=[np.r_[track.events[k],track.t+ev[j]] for k,j in enumerate((0,2))]
    loss,err=settled(traces,end,track.period)
    return traces,loss,err


def sequence(j, letters, h, chart, cache):
    tr=Track(h)
    P=tr.period
    init=read_state(tr,chart)
    assert abs(init['chart_lag']-DELAY)<0.00001
    start=((j/8-PH)%1)*P
    states=[]
    releases=[]
    for k,c in enumerate(letters):
        tr.until(start+k*P)
        row=read_state(tr,chart)
        states.append(row)
        dv=-.01 if c=='1' else .01
        kick(tr.y,dv)
        tr.until(start+(k+WIDTH)*P)
        kick(tr.y,-dv)
        prefix=letters[:k+1]
        if k==3 or prefix not in cache:
            traces,loss,err=release(tr)
            cache[prefix]=(loss,err)
        releases.append(cache[prefix][0])
    # 'traces' contains all actual ticks up to pulse four and all ticks in its free tail.
    boundary=[start+k*P for k in range(5)]
    lags=[lag_at(t,traces) for t in boundary]
    turns=np.rint(lags).astype(int)
    assert turns[0]==0
    equal=np.diff(turns).tolist()
    tail=equal[:3]+[loss-int(turns[3])]
    assert all(b in (0,1) for b in equal+tail)
    for k,row in enumerate(states):
        past=np.asarray(traces[1])
        past=past[past<=boundary[k]]
        last_period=past[-1]-past[-2] if len(past)>1 else P
        causal=(boundary[k]-past[-1])/last_period
        row.update(h=h,j=j,input=letters,k=k+1,t_over_P=boundary[k]/P,
                   causal_rail_phase=causal%1,
                   rail_phase=tick_phase(boundary[k],traces[1])%1,
                   tick_lag=lags[k],next_tick_lag=lags[k+1],
                   lost_in_period=equal[k],prefix_release_loss=releases[k])
    def bitstring(v): return ''.join(str(x) for x in v)
    return states,dict(h=h,j=j,input=letters,one_period=bitstring(equal),
                       final_settled=bitstring(tail),prefix_release=bitstring(releases),
                       final_loss=loss,final_err=err,period=P,
                       prepared_chart_lag=init['chart_lag'])


def run_grid(h,chart):
    records=[]
    states=[]
    for j in range(8):
        cache={}
        for letters in INPUTS:
            s,r=sequence(j,letters,h,chart,cache)
            states.extend(s)
            records.append(r)
    return pd.DataFrame(states),pd.DataFrame(records)


def summarize(states,rows):
    # Re-expand all cyclic cuts; each conditional H is an exact enumeration of 8 starts.
    controls=pd.read_csv(RELAY/'data/impulses.csv')
    control={(round(r.window*8),'1' if r.dv<0 else '2'): -r.label
             for r in controls.itertuples() if r.delay==DELAY and r.dv!=0}
    assert len(control)==16
    for r in rows.itertuples():
        assert int(r.prefix_release[0])==control[r.j,r.input[0]]
    observables=('one_period','final_settled','prefix_release')
    hh=[]
    cuts=[]
    out={}
    for key in observables:
        hist={s:Counter(rows.loc[rows.input==s,key]) for s in INPUTS}
        for s in INPUTS:
            assert sum(hist[s].values())==8
            hh.extend(dict(readout=key,input=s,output=y,count=hist[s][y],denominator=8) for y in BITS)
        by_word={}
        lookup={(r.input,r.j):getattr(r,key) for r in rows.itertuples()}
        for name,word in zip('AB',WORDS):
            outputs=[]
            for i in range(24):
                s=(word+word)[i:i+4]
                for j in range(8):
                    y=lookup[s,j]
                    outputs.append(y)
                    cuts.append(dict(readout=key,word=name,cut=i,j=j,input=s,output=y))
            by_word[name]=Counter(outputs)
        for y in BITS:
            signed=sum((-1)**s.count('2')*hist[s][y] for s in INPUTS)
            assert by_word['A'][y]-by_word['B'][y]==signed
        out[key]={name:{y:h[y] for y in BITS if h[y]} for name,h in by_word.items()}
        out[key]['delta_1010']=str(Fraction(by_word['A']['1010']-by_word['B']['1010'],192))
    ref=states[states.k==1].set_index(['j','input']).rail_phase
    states['rail_phase_drift']=circle(states.rail_phase-states.set_index(['j','input']).index.map(ref).to_numpy())
    states['rail_phase_error']=circle(states.rail_phase-states.j/8)
    cref=states[states.k==1].set_index(['j','input']).causal_rail_phase
    states['causal_phase_drift']=circle(states.causal_rail_phase-states.set_index(['j','input']).index.map(cref).to_numpy())
    by_k=[]
    for k,d in states.groupby('k'):
        by_k.append(dict(k=int(k),max_abs_phase_drift=float(d.rail_phase_drift.abs().max()),
                         max_abs_phase_error=float(d.rail_phase_error.abs().max()),
                         max_abs_causal_drift=float(d.causal_phase_drift.abs().max()),
                         chart_lag_range=[float(d.chart_lag.min()),float(d.chart_lag.max())],
                         ticks_lag_range=[float(d.tick_lag.min()),float(d.tick_lag.max())],
                         max_chart_q_residual=float(d.off_orbit_q_focal.abs().max()),
                         max_speed_outside_chart=float(d.outside_speed.max())))
    return out,by_k,pd.DataFrame(hh),pd.DataFrame(cuts)


def main():
    OUT.mkdir(exist_ok=True)
    chart=OrbitChart()
    t0=time.monotonic()
    for h in STEPS:
        sequence(0,'1212',h,chart,{})
    calibration=time.monotonic()-t0
    summary=dict(input_sha=os.getenv('GITHUB_SHA'),run_id=os.getenv('GITHUB_RUN_ID'),
                 python=platform.python_version(),site=platform.platform(),calibration_seconds=calibration,
                 forecast_seconds=[calibration*40,calibration*180],grids={})
    reference=None
    for h in STEPS:
        t0=time.monotonic()
        states,rows=run_grid(h,chart)
        dist,checks,hh,cuts=summarize(states,rows)
        stem=str(h)
        states.to_csv(OUT/f'states_{stem}.csv',index=False)
        rows.to_csv(OUT/f'paths_{stem}.csv',index=False)
        if reference is None:
            reference=rows
        else:
            for key in ('j','input','one_period','final_settled','prefix_release'):
                assert list(reference[key])==list(rows[key]), ('grid mismatch',key)
        summary['grids'][stem]=dict(seconds=time.monotonic()-t0,distributions=dist,alignment=checks,
                                    max_final_err=float(rows.final_err.max()))
    hh.to_csv(OUT/'H.csv',index=False)
    cuts.to_csv(OUT/'cuts.csv',index=False)
    (OUT/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary),flush=True)


if __name__=='__main__':
    main()
