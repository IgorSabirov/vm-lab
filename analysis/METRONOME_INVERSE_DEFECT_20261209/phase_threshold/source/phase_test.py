"""Reciprocal phase rotors. Run from any directory with Python, NumPy, SciPy and Matplotlib."""
import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

OUT = Path(__file__).resolve().parent
M, DETUNING, K0, N = 4., .8, 1., 9
PERIOD = 2*np.pi


def velocity_flow(detuning, coupling, mass=M):
    def flow(t, state):
        angle, velocity = state
        return velocity, (detuning - velocity - coupling*np.sin(angle))/mass
    return flow


def solve(flow, interval, start, **kwargs):
    sol = solve_ivp(flow, interval, start, method="DOP853", rtol=2e-10,
                    atol=2e-12, **kwargs)
    if not sol.success:
        raise RuntimeError(sol.message)
    return sol


def gap_at_section(coupling, offset=1e-6, detuning=DETUNING):
    """Match the saddle's outgoing and incoming manifolds half a turn apart."""
    saddle = np.pi-np.arcsin(detuning/coupling)
    curvature = -coupling*np.cos(saddle)
    root = np.sqrt(1+4*M*curvature)
    unstable, stable = (-1+root)/(2*M), (-1-root)/(2*M)
    flow = velocity_flow(detuning, coupling)

    def cut(t, state):
        return state[0] - (saddle + np.pi)
    cut.terminal = True

    def hit(t_end, displacement, velocity):
        tr = solve(flow, (0., t_end), (saddle+displacement, velocity),
                   events=cut, max_step=.3)
        if not len(tr.y_events[0]):
            raise RuntimeError("The chosen section was not reached")
        return tr.y_events[0][0, 1]

    outgoing = hit(200, offset, unstable*offset)
    incoming = hit(-200, PERIOD-offset, -stable*offset)
    return outgoing-incoming


def rotation(detuning, coupling=K0):
    """Positive rotating branch, initialized at high slip speed."""
    flow = velocity_flow(detuning, coupling)
    tr = solve(flow, (0, 220), (0., 1.8), max_step=.7)
    a, v = tr.y[:, -1]
    level = PERIOD*(np.floor(a/PERIOD)+1)

    def section(t, state):
        return state[0]-level
    section.terminal = True
    section.direction = 1
    tr = solve(flow, (0, 100), (a, v), events=section, max_step=.5)
    vel = tr.y_events[0][0, 1]

    def next_turn(t, state):
        return state[0]-PERIOD
    next_turn.direction = 1
    next_turn.terminal = True
    cycle = solve(flow, (0, 100), (0., vel), events=next_turn,
                  dense_output=True, max_step=.4)
    t_cycle = cycle.t_events[0][0]
    return PERIOD/t_cycle, t_cycle, cycle


def ensemble(coupling_peak, ramp, hold, post, times, points, detuning=DETUNING):
    """Common coupling envelope, blind to the phase. One vectorized simulation."""
    count = points.shape[1]

    def coupling(t):
        if t < ramp:
            return K0 + (coupling_peak-K0)*t/ramp
        if t <= ramp+hold:
            return coupling_peak
        if t < 2*ramp+hold:
            return K0 + (coupling_peak-K0)*(2*ramp+hold-t)/ramp
        return K0

    def flow(t, state):
        a, v = state[:count], state[count:]
        return np.r_[v, (detuning-v-coupling(t)*np.sin(a))/M]

    t_off = 2*ramp+hold
    # Cut the solve at all corners of the open-loop envelope.
    edges = [0, ramp, ramp+hold, t_off, t_off+post]
    y = points.ravel()
    traces = []
    for left, right in zip(edges, edges[1:]):
        sol = solve(flow, (left,right), y, dense_output=True, max_step=1.0)
        sel = (times >= left if left==0 else times>left) & (times<=right)
        if np.any(sel):
            traces.append(sol.sol(times[sel]))
        y = sol.y[:, -1]
    tr = np.concatenate(traces, axis=1)
    return tr[:count], tr[count:], np.array([coupling(t) for t in times])


def analyze():
    kc = brentq(gap_at_section, 1.1, 2.2, xtol=2e-11)
    delta_retrap = brentq(lambda d:gap_at_section(K0,detuning=d),.45,.78,xtol=2e-11)
    offsets = {str(off):brentq(lambda k:gap_at_section(k, off),1.1,2.2)
               for off in [1e-4,1e-5,1e-7]}
    q, period, cycle = rotation(DETUNING)
    derivs = {}
    for step in (1e-3,3e-4,1e-4,3e-5):
        derivs[str(step)] = (rotation(DETUNING+step)[0]-
                             rotation(DETUNING-step)[0])/(2*step)
    slope = derivs["3e-05"]
    shifts = {"running":(1-slope**2)/(N+1), "locked":1/(N+1)}
    # Finite quasi-static frequency perturbations of each physical oscillator.
    # Average exactly over independent ±sigma offsets using a binomial core.
    from math import comb
    sigma = 3e-4
    stats = {}
    for branch in ["uncoupled","running","locked"]:
        means, weights = [], []
        for n_plus in range(N+1):
            core_offset = sigma*(2*n_plus-N)/N
            for sign in (-1,1):
                local = DETUNING+sign*sigma
                det = local-core_offset
                slip = {"uncoupled":det,"locked":0.}.get(branch)
                if slip is None:
                    slip = rotation(det)[0]
                means.append((N*core_offset+local-slip)/(N+1))
                weights.append(comb(N,n_plus)/2**(N+1))
        mean = np.average(means, weights=weights)
        var = np.average((np.array(means)-mean)**2, weights=weights)
        stats[branch] = {"mean_frequency":mean, "variance":var,
                         "delta_Q":1-var/(sigma**2/N)}
    ramp, hold, post = 200.,160.,800.
    t_off=2*ramp+hold
    times=np.arange(0., t_off+post+.25,.25)
    phases=cycle.sol(np.arange(32)*period/32)
    train_summary={}
    plots={}
    for peak in (1.,1.4,1.6999,1.701,1.8):
        ang,vel,k=ensemble(peak,ramp,hold,post,times,phases)
        window=times>=times[-1]-200
        span=np.ptp(ang[:,window],axis=1)
        vmean=(ang[:,-1]-ang[:,np.flatnonzero(window)[0]])/200
        locked=(span < 1e-5)&(np.max(np.abs(vel[:,window]),axis=1)<1e-5)
        train_summary[str(peak)]={"locked":int(sum(locked)),"total":len(locked),
                                  "final_window_slip_rate_range":[min(vmean),max(vmean)]}
        plots[str(peak)]=(times,k,vel[0],ang[0])
    report={"mass":M,"detuning":DETUNING,"initial_and_final_coupling":K0,
            "core_size":N,"rotation_rate":q,"rotation_period":period,
            "derivative_vs_step":derivs,"linear_delta_Q":shifts,
            "finite_probe_sigma":sigma,"finite_probe_checks":stats,
            "quasistatic_Kcritical":kc,"retrapping_detuning_at_K0":delta_retrap,"saddle_offset_check":offsets,
            "ramp_duration":ramp,"hold_duration":hold,"time_after_training":post,
            "training":train_summary}
    return report,plots


def draw(report, plots):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig = plt.figure(figsize=(8.8,7.8))
    grid = fig.add_gridspec(3,1,height_ratios=[1,1.45,.95],hspace=.45)
    ax=fig.add_subplot(grid[0])
    bx=fig.add_subplot(grid[1],sharex=ax)
    qx=fig.add_subplot(grid[2])
    ax.tick_params(labelbottom=False)
    colors={"1.4":"#3f698f","1.8":"#b44b12"}
    for key,color in colors.items():
        t,k,velocity,angle=plots[key]
        ax.plot(t,k,color=color,label=f"Пик K = {key}")
        # A centered 25-time-unit window damps the within-cycle speed modulation.
        lag=100
        bx.plot((t[lag:]+t[:-lag])/2,(angle[lag:]-angle[:-lag])/(t[lag:]-t[:-lag]),
                color=color,label=f"Пик K = {key}")
    ax.axhline(report["quasistatic_Kcritical"],ls=":",color="#454545",
               label="Порог срыва вращения")
    off=2*report["ramp_duration"]+report["hold_duration"]
    for a in (ax,bx):
        a.axvline(off,ls="--",color="#666666",lw=1)
        a.axvspan(off,t[-1],color="#ecefe7",alpha=.7,zorder=-2)
        a.spines[["top","right"]].set_visible(False)
        a.grid(axis="y",alpha=.2)
    ax.legend(loc="upper right",fontsize=9)
    ax.set_ylabel("Связь K")
    bx.set_ylabel("Средняя скорость\nотносительной фазы")
    bx.set_xlabel("Время модели")
    bx.text(off+20,.38,"Тренировка снята, K = 1",fontsize=10)
    ax.set_title("Одинаковая конечная связь, два устойчивых режима",loc="left",weight="bold")
    labels=["Проскальзывание","Захват"]
    vals=[100*report["finite_probe_checks"][b]["delta_Q"] for b in ("running","locked")]
    qx.barh(labels,vals,color=list(colors.values()),height=.48)
    qx.axvline(0,color="#454545",lw=.8)
    qx.set_xlim(-10.5,13.2)
    qx.set_xlabel("Снижение дисперсии хода общей фазы после тренировки, %")
    for pos,val in enumerate(vals):
        qx.text(val+(.3 if val>0 else -.3),pos,f"{val:+.2f}%",va="center",ha="left" if val>0 else "right")
    qx.spines[["top","right","left"]].set_visible(False)
    qx.invert_yaxis()
    fig.subplots_adjust(left=.19,right=.97,top=.94,bottom=.09)
    fig.savefig(OUT/"phase_capture.png",dpi=170)
    plt.close(fig)


if __name__=="__main__":
    report, traces=analyze()
    (OUT/"results.json").write_text(json.dumps(report,indent=2)+"\n",encoding="utf-8")
    print(json.dumps(report,indent=2))
    left, right = traces["1.4"], traces["1.8"]
    np.savetxt(OUT/"traces.csv",np.column_stack([left[0],left[1],left[3],left[2],right[1],right[3],right[2]]),
               header="time,K_1p4,relative_phase_1p4,relative_speed_1p4,K_1p8,relative_phase_1p8,relative_speed_1p8",
               delimiter=",",comments="",fmt="%.9g")
    draw(report,traces)
