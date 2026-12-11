"""Two independently addressed sliders on the archived BH1 moving base."""
import json
import platform
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "relay_slip"))
from full import run
from threshold import orbit, state
from replay import replay_forks

DELTA = .01
N = 1000
TAGS = (0, 300)
GRIDS = (.025, .0125, .00625)
FORKS = ((0, 0), (1, 0), (0, 1), (1, 1))


def prepare(h):
    y, s = state(.28, .01965, h)
    # Cluster order: tagged B, 300 synchronized A, 699 other B.
    groups = np.array([1]*300 + [0] + [2]*699)
    initial = np.r_[y[0], y[2:5][groups], y[5:8][groups], s[groups]]
    return initial, orbit(h)[2]


def observe(initial, period, h, intervention):
    # External local velocity writes. Positions, relays and initial rail speed are held fixed.
    z = initial.copy()
    addressed = 1 + N + np.array(TAGS)
    z[addressed] -= DELTA*np.array(intervention)
    changed = np.flatnonzero(z != initial)
    assert np.array_equal(changed, addressed[np.array(intervention, bool)])
    bits = (z[addressed] < initial[addressed] - DELTA/2).astype(int)
    assert tuple(bits) == intervention
    _, ticks = run(z, 2*period, h)
    return np.array([ticks[i][0]/period for i in TAGS])


def run_grid(h):
    initial, period = prepare(h)
    times = {k: observe(initial, period, h, k) for k in FORKS}
    baseline = times[0,0]
    replay = replay_forks(initial, period, h, FORKS, TAGS, DELTA)
    sham_error = float(np.max(np.abs(replay[0,0] - baseline)))
    assert sham_error < 1e-9, sham_error
    assert replay[1,0][1] == replay[0,0][1] and replay[0,1][0] == replay[0,0][0]
    return dict(h=h, period=period, replay_sham_error=sham_error,
                replay_shifts_in_P={f"{a}{b}": (v-replay[0,0]).tolist() for (a,b),v in replay.items()},
                initial_tag_velocities=initial[1+N+np.array(TAGS)].tolist(),
                first_ticks_in_P={f"{a}{b}": v.tolist() for (a,b),v in times.items()},
                tick_shifts_in_P={f"{a}{b}": (v-baseline).tolist() for (a,b),v in times.items()})


def main():
    start = time.perf_counter()
    # Measure preparation and one full-ensemble trajectory on the coarsest grid.
    y, p = prepare(GRIDS[0])
    observe(y,p,GRIDS[0],(0,0))
    cal = time.perf_counter()-start
    expected = cal * len(FORKS) * sum(GRIDS[0]/h for h in GRIDS)
    print("calibration/forecast/range seconds",cal,expected,[.1*expected,4*expected],flush=True)
    start = time.perf_counter()
    data = [run_grid(h) for h in GRIDS]
    result = dict(python=platform.python_version(), preparation_phase=.28, delay=.01965,
                  velocity_write=-DELTA, tag_indices=TAGS, calibration_s=cal,
                  forecast_s=expected, actual_s=time.perf_counter()-start, grids=data)
    Path("two_ports.json").write_text(json.dumps(result,indent=2)+"\n")
    for row in data:
        print("PORT_DATA "+json.dumps(row), flush=True)


if __name__ == "__main__":
    main()
