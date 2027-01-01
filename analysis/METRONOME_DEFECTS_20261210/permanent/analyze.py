"""Summarize every member's phase in the terminal window and render the figure."""
import csv
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from dynamics import DATA, ROOT, strobe, wrap

def summarize_random():
    rows=[]
    for f in sorted(DATA.glob('random_*_24000_*.npz')):
        _,seed,delta,duration,h=f.stem.split('_')
        d=np.load(f)
        ticks=np.split(d['ticks'],np.cumsum(d['counts'])[:-1])
        grid,phases=strobe(ticks,0)
        spreads=[]
        for section in (phases[:300],phases[301:]):
            # Distance from first member of its own type, modulo the cycle.
            spreads.append(np.max(np.abs(wrap(section-section[0])))*360)
        rel_d=phases[300]-phases[301]
        z=float(delta)
        rows.append(dict(seed=int(seed),delta=z,h=float(h),samples=len(grid),
            B_A_deg=np.median(wrap(phases[301]))*360,
            B_A_range_deg=np.ptp(phases[301])*360,
            D_B_deg=wrap(np.median(rel_d))*360 if np.ptp(rel_d)<.01 else '',
            D_B_range_deg=np.ptp(rel_d)*360,D_B_change_cycles=rel_d[-1]-rel_d[0],
            max_A_member_deviation_deg=spreads[0],max_B_member_deviation_deg=spreads[1]))
    for r in rows:
        c=next(x for x in rows if x['h']==r['h'] and x['seed']==r['seed'] and x['delta']==0)
        r['delta_B_A_deg']=r['B_A_deg']-c['B_A_deg']
    with (DATA/'random_summary.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
    return rows

def check(rows):
    assert len(rows)==12
    for r in rows:
        assert r['samples']>=230
        assert max(r['max_A_member_deviation_deg'],r['max_B_member_deviation_deg'])<1e-6
        if r['delta']==0:
            assert abs(r['D_B_deg'])<1e-6
        elif r['delta']<0:
            assert abs(r['D_B_deg']-29.419)<.03
            assert -.11<r['delta_B_A_deg']<-.07
        else:
            assert r['D_B_change_cycles'] < -3
            assert r['B_A_range_deg']>.3
    with (DATA/'captured_summary.csv').open() as f:
        stats=list(csv.DictReader(f))
    for h in (.05,.025,.0125):
        clean,locked,slip=(next(x for x in stats if float(x['h'])==h and float(x['delta'])==d)
                            for d in (0,-.01,.01))
        assert float(clean['phase_D_B_degrees'])==0.
        assert abs(float(locked['phase_D_B_degrees'])-29.419)<.001
        assert abs(float(locked['delta_B_A_degrees'])+.09205)<.0001
        assert 60<float(slip['mean_cycles_per_lost_turn'])<64

def plot():
    baseline=np.load(DATA/'captured_0_0.0125.npz')
    clean_phase=np.median(wrap(baseline['b_rel_a'][-400:]))*360
    fig,axes=plt.subplots(2,2,figsize=(10,6),layout='constrained')
    for col,(delta,color) in enumerate([(-.01,'#006D77'),(.01,'#8C4B11')]):
        a=np.load(DATA/f'captured_{delta:g}_0.0125.npz')
        n=a['t']/np.median(np.diff(baseline['ticks_a'][-400:]))
        for ax in axes[:,col]:
            ax.axhline(0,color='#586575',ls='--',linewidth=1,label='Без дефекта')
            ax.grid(alpha=.22)
            ax.spines[['top','right']].set_visible(False)
        axes[0,col].set_title(f'Один B с b = {0.1+delta:.2f}'.replace('.',','))
        units=360 if delta<0 else 1
        axes[0,col].plot(n,units*(a['d_rel_b']-np.rint(a['d_rel_b'][0])),color=color)
        axes[0,col].set_ylabel('Фаза дефекта минус фаза B, '+('градусы' if delta<0 else 'обороты'))
        axes[0,col].set_xlim(0,250 if delta<0 else 2400)
        axes[0,col].set_xlabel('Время после изменения мотора, периоды контроля')
        ab=wrap(a['b_rel_a'])*360-clean_phase
        axes[1,col].plot(n,ab,color=color)
        axes[1,col].set_xlim(0,250)
        axes[1,col].set_ylabel('Изменение сдвига B−A, градусы')
        axes[1,col].set_xlabel('Время после изменения мотора, периоды контроля')
    axes[0,0].legend(frameon=False,loc='lower right')
    fig.savefig(ROOT/'phase_response.png',dpi=180)
    plt.close(fig)

if __name__=='__main__':
    check(summarize_random())
    plot()
    print('Checks passed.')
