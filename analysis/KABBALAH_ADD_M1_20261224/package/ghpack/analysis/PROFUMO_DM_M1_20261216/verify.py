"""Offline reconstruction of observables from archived tables, without rerunning dynamics."""
import csv
import hashlib
import itertools
import json
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
BBN = ROOT / 'bbn_m1/out'


def table(path):
    with path.open(newline='', encoding='utf-8') as handle:
        return list(csv.DictReader(handle))


def one(rows, **keys):
    matches = [r for r in rows if all(r[key] == str(val) for key, val in keys.items())]
    if len(matches) != 1:
        raise ValueError((keys, len(matches)))
    return matches[0]


def close(x, y, tol):
    if not math.isclose(x, y, rel_tol=0., abs_tol=tol):
        raise ValueError((x, y, tol))


def published(replay):
    archive = ROOT / 'profumo/runs/03'
    original = {p.name for p in archive.iterdir() if p.name != 'log.json'}
    if {p.name for p in replay.iterdir()} != original:
        raise ValueError('missing or unexpected replay file')
    same = sorted(name for name in original if
                  (archive/name).read_bytes() == (replay/name).read_bytes())
    # Binary identity is diagnostic only. Account for libm differences in the checks.
    comparison = table(replay/'comparison.csv')
    baseline = table(archive/'comparison.csv')
    if len(comparison) != len(baseline):
        raise ValueError('comparison length')
    for r in baseline:
        current = one(comparison, id=r['id'], metric=r['metric'])
        if (r['published'], r['verdict']) != (current['published'], current['verdict']):
            raise ValueError(r)
        if r['analytic']:
            close(float(r['analytic']), float(current['analytic']), 1e-8)
    rows = table(replay/'matched.csv')
    if sorted(float(r['a']) for r in rows) != [.95, .99, 1., 1.01, 1.05]:
        raise ValueError('PBH input grid')
    for row in rows:
        r = float(row['a'])
        close(float(row['primary']), 1., 1e-11)
        close(float(row['b']) / r**2.25, 1., 1e-12)
        close(float(row['secondary']) * r**6, 1., 1e-12)
        close(r**4.5 / (r**1.25)**2, r**2, 1e-14)
    r = 1.01
    return dict(bytes_identical=same, n_files=len(original),
                bg_map_agree=[v['id'] for v in comparison if v['metric'] == 'BG'
                              and v['scope'] == 'map' and v['verdict'] == 'agree'],
                rounding_mismatch=[v['id']+'_'+v['metric'] for v in comparison
                                   if v['verdict'] == 'rounding_mismatch'],
                max_abs_fraction_residual=max(abs(float(x['residual'])) for x in rows),
                r=r, Vb_ratio=r**2.25, M_ratio=r**-6, T_ann_ratio=r**3,
                beta_ratio=r**-3, narrow_number_ratio=r**6, fixed_bias_f_ratio=r**2)


def feedback():
    folder = ROOT/'bh1'
    origin = json.loads((folder/'source.json').read_text())
    for name, sha in origin['git_blobs'].items():
        data = (folder/name).read_bytes()
        if hashlib.sha1(b'blob %d\0' % len(data) + data).hexdigest() != sha:
            raise ValueError(name)
    diff = table(folder/'differences.csv')
    sub = table(folder/'substitutions.csv')
    ref = table(folder/'factors.csv')
    def tick(mesh, mode, number):
        return one(diff, N=mesh, test=mode, tick=number)
    result = {}
    for n in (1024, 2048, 4096, 8192):
        entry = tick(n, 'main', 8)
        if (entry['b_AC'], entry['b_CA']) != ('0', '0'):
            raise ValueError('next commands disagree')
        result[str(n)] = {'delta_P8_ns': float(entry['delta_P_ns'])}
        if n == 1024:
            continue
        # A bit selects which preparation provides each of the three variables.
        values = {}
        for f, v, a in itertools.product(range(2), repeat=3):
            row = one(sub, N=n, field=('A', 'C')[f], origin_v=('AC', 'CA')[v],
                      origin_alpha=('AC', 'CA')[a])
            values[f, v, a] = float(row['P8'])
        parts = {}
        for i, name in enumerate(('field', 'speed', 'angle')):
            increments = []
            for order in itertools.permutations(range(3)):
                bits = [int(order.index(j) < order.index(i)) for j in range(3)]
                first = values[tuple(bits)]
                bits[i] = 1
                increments.append((values[tuple(bits)]-first)*1e9)
            parts[name] = math.fsum(increments)/6
            check = one(ref, N=n, term=name)
            for key, x in [('mean', parts[name]), ('min', min(increments)), ('max', max(increments))]:
                close(x, float(check[key+'_ns']), 1e-5)
        close(sum(parts.values()), float(entry['delta_P_ns']), 1e-5)
        result[str(n)]['parts_ns'] = parts
    for mode in ('root','main'):
        t7 = tick(8192, mode, 7)
        result[mode] = dict(delta_P7_ns=float(t7['delta_P_ns']), delta_v7_rad_s=float(t7['delta_v']),
                            delta_P8_ns=float(tick(8192, mode, 8)['delta_P_ns']))
    close(result['root']['delta_P7_ns'], 0., 0.)
    close(result['root']['delta_P8_ns'], 262.05545, 5e-6)
    return result


def inertia():
    # Same mechanical constants as in bbn_m1/inputs/active.cpp.
    b = .0086*.027 - .019*.025
    I = .0086*.027**2 + .019*.025**2
    M = .12 + 7*(.13+.019+.0086)
    q, v, u = .2, 5., .35
    def D(t, swap):
        angles = (q+(v+swap)*t, -q+(v-swap)*t)
        return M - b*b/I*(5+sum(math.cos(x)**2 for x in angles))
    def slope(h, swap):
        return ((D(h, swap)-D(h, -swap))-(D(-h, swap)-D(-h, -swap)))/(2*h)
    exact = 4*b*b/I*u*math.sin(2*q)
    approx = [slope(h, u) for h in (1e-4, 5e-5, 2.5e-5)]
    close(D(0, u), D(0, -u), 0.)
    close(slope(1e-4, 0.), 0., 0.)
    close(approx[-1], exact, 1e-8)
    return dict(D_kg=D(0, u), delta_Ddot_kg_per_s=exact, symmetric_kg_per_s=approx)


def probe():
    rows = table(BBN/'equal_period.csv')
    periods = [float(r['T']) for r in rows]
    close(max(periods)-min(periods), 0., 1e-10)
    probes = {}
    for step in (160, 80, 40):
        def pick(load, kick, n):
            return one(rows, load=load, kick=kick, step_us=step, tick=n)
        def signal(load, kick, n):
            row = pick(load, kick, n)
            dt = (float(row['elapsed'])-n*float(row['T']))*1e9
            close(dt, float(row['dt_ns']), 1e-5)
            return dt
        for which in ('A', 'tuned'):
            for n in range(1,7):
                close(signal(which, .35, n), signal(which, -.35, n), .001)
                close(signal(which, 0., n), 0., .001)
        probes[str(step)] = [signal('A', .35, n)-signal('tuned', .35, n) for n in range(1,7)]
        for x, y in zip(probes[str(step)], (51.116, 114.107, 119.403, 177.105, 143.243, 195.392)):
            close(x, y, .001)
    a, b = [pick(key, 0., 1) for key in ('A', 'tuned')]
    return dict(period_spread_s=max(periods)-min(periods), T_A_s=float(a['T']),
                delta_k_N_m=float(b['dk']), x3_change_pct=100*(float(b['x3_um'])/float(a['x3_um'])-1),
                accumulated_difference_ns_by_step_us=probes)


def phase():
    controls = table(BBN/'controls.csv')
    base, scaled = [one(controls, tag=x) for x in ('base','scaled')]
    close(float(scaled['v50'])/float(base['v50']), .5, 1e-7)
    close(float(scaled['area50'])/float(base['area50']), 2., 1e-7)
    data = table(BBN/'two_point.csv')
    def p(tag, r):
        return float(one(data, tag=tag, stride=1, r_light_s=r)['P00'])
    close(p('scaled', .01), p('base', .02), 1e-7)
    out = {}
    for tag in ('base', 'scaled', 'speed_only', 'constants', 'less_heat'):
        rows = table(BBN/('outputs_'+tag+'.csv'))
        row = one(rows, solver='BDF', points=1025)
        out[tag] = {k:float(row[k]) for k in ('Yp', 'D_H')}
    for k in ('Yp','D_H'):
        close(out['scaled'][k]/out['base'][k], 1., 2e-6)
        if abs(out['speed_only'][k]/out['base'][k]-1) < 2e-6:
            raise ValueError('uncompensated speed-only control')
    return dict(BDF_1025=out, P00_at_0p01_light_s=[p(t,.01) for t in ('base','scaled')],
                P00_scaled_minus_base_2r=p('scaled', .01)-p('base', .02))


if __name__ == '__main__':
    results = {'profumo':published(Path(sys.argv[1])), 'BH1':feedback(),
               'inertia':inertia(), 'M1':probe(), 'R135':phase()}
    Path(sys.argv[2]).write_text(json.dumps(results, indent=2, allow_nan=False)+'\n')
    print('PASS: PBH, BH1, instantaneous inertia, active probe and R135')
