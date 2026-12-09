"""Extract the reported masses, fluxes, wall positions and null signs from two published datasets."""
import argparse
import gzip
import io
import json
import math
import tarfile
from pathlib import Path
import numpy as np


def read_table(archive, name):
    m = next(m for m in archive if m.isfile() and Path(m.name).name == name)
    content = archive.extractfile(m).read()
    if name.endswith('.gz'):
        content = gzip.decompress(content)
    return np.atleast_1d(np.genfromtxt(io.BytesIO(content), names=True, delimiter=','))


def metrics(folder, run):
    with tarfile.open(folder / (run['tag'] + '.tgz')) as archive:
        history = read_table(archive, 'radial-series.csv')
    with tarfile.open(folder / (run['tag'] + '.tgz')) as archive:
        profiles = read_table(archive, 'profiles.csv.gz')
    alpha = run['alpha']
    data = {key: run[key] for key in ('tag','alpha','dx','smoothing','box','annuli','exit_code','stderr','last_sample')}
    for t in (0, 3):
        row = history[np.argmin(abs(history['t']-t))]
        data[f'Mt_{t}'] = {k:float(row[k]) for k in ('t','wall_R','peak_R','nu0','rho0','rhobg','R0','twogm0','energy_flux0','q_flux0')}
    data['minimum_sampled_fd_margin'] = float(min(history['min_future_margin_fd']))
    data['max_sampled_gamma_constraint_x_le_16'] = float(max(history['max_gamma_constraint']))
    seed = profiles[profiles['t']==0]
    seed_R = float(seed['R'][np.argmin(abs(seed['R']-12.))])
    seed_L = float(seed['twogm'][np.argmin(abs(seed['R']-12.))])
    data['initial_mass_excess_at_R_near_12'] = 4*math.pi*(seed_L/alpha-history['rhobg'][0]*seed_R**3/3)
    data['initial_radius_used'] = seed_R
    data['initial_max_abs_energy_current_on_saved_mesh'] = float(max(abs(seed['j'])))
    events = run['events']
    data['event_count'] = len(events)
    if events:
        first, last = events[0],events[-1]
        def format_event(e):
            return {k:float(v) for k,v in e.items() if k!='kind'}
        data['first'] = format_event(first)
        data['last'] = format_event(last)
        t,R = float(first['t']),float(first['R'])
        row=history[np.argmin(abs(history['t']-t))]
        data['mass_AH_v2_over_M'] = 4*math.pi*R/alpha
        data['mass_FLRW_same_R_v2_over_M'] = 4*math.pi*row['rhobg']*R**3/3
        data['causally_protected_to_x'] = float(row['outer_causal_label'])
        data['H_bg_times_R_AH'] = float(math.sqrt(alpha*row['rhobg']/3)*R)
        last_slice = profiles[profiles['t']==profiles['t'][-1]]
        for sample, e in (('first', first),('last', last)):
            snap = profiles[np.isclose(profiles['t'],float(e['t']),atol=1e-9,rtol=0)]
            if len(snap):
                rho_minus_pr = np.interp(float(e['x_out']),snap['i']*run['dx'],snap['rho']-snap['pr'])
                data[sample]['ingoing_derivative_theta_plus_source_estimate'] = float(-2/float(e['R'])**2+alpha*rho_minus_pr)
        data['last_snapshot_min_Gamma'] = float(min(last_slice['Gamma']))
        x = last_slice['i']*run['dx']
        data['last_snapshot_sign_crossings'] = {}
        for name, values in (('Gamma',last_slice['Gamma']),('U_plus_Gamma',last_slice['U']+last_slice['Gamma']),
                             ('U_minus_Gamma',last_slice['U']-last_slice['Gamma'])):
            crossings = []
            for i in np.nonzero(values[:-1]*values[1:]<0)[0]:
                frac = values[i]/(values[i]-values[i+1])
                crossings.append(dict(x=float(x[i]+frac*(x[i+1]-x[i])),
                                      R=float(last_slice['R'][i]+frac*(last_slice['R'][i+1]-last_slice['R'][i]))))
            data['last_snapshot_sign_crossings'][name] = crossings
    return data


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('verification',type=Path)
    p.add_argument('threshold',type=Path)
    args=p.parse_args()
    cases=json.loads((args.verification/'runs.json').read_text())
    original=[r for r in cases if r['kind']=='single' and r['alpha']>0 and r['dx']==.01]
    shell=[r for r in cases if r['kind']=='layer' and r['alpha']==.1 and r['separation']==6.5]
    threshold={r['tag']:r for r in json.loads((args.threshold/'runs.json').read_text())}
    confirmed=json.loads((args.threshold/'confirmations.json').read_text())
    tags=dict.fromkeys(tag for c in confirmed for tag in c['tags'])
    out={'units':'M=v=1; masses in v^2/M, radial labels, radii and time in 1/M',
         'single_spheres':[metrics(args.verification,r) for r in original],
         'isolated_wide_depression':[metrics(args.verification,r) for r in shell],
         'threshold_tests':confirmed,'threshold_records':{k:metrics(args.threshold,threshold[k]) for k in tags}}
    print(json.dumps(out,indent=2,allow_nan=False))


if __name__=='__main__':
    main()
