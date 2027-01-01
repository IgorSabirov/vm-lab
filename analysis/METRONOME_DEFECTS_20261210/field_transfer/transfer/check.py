"""Finite mechanical implementation of the archived lattice field equations.

The coordinates are unwrapped rotor angles. Endpoints are fixed. No metronome
escapements or moving platform are present. Use the archived forces unchanged.
"""
import csv
from pathlib import Path
import numpy as np
from fields import evolve, CUT

G = 20.
MU = 0.4
END = 80.
ROOT = Path(__file__).resolve().parent


def summarize(run, name, dx, box):
    rec = run['rows']
    final = rec[-1]
    first = next((r['t'] for r in rec if r['walls'] == 2), None)
    return dict(case=name, dx=dx, half_length=box, coordinates=3*len(run['x']),
                t_start=rec[0]['t'], t_end=final['t'], first_sample_two_walls=first,
                walls=final['walls'], right_wall=final['wall'], energy_B=final['EB'],
                center_B_turns=final['center_turns'], parent_a=final['parent_a'],
                parent_b=final['parent_b'],
                relative_energy_drift=max(abs(r['E']/rec[0]['E']-1) for r in rec))


def main():
    rows = []
    for dx, box in ((0.4,66.4),(0.2,66.4),(0.4,132.8)):
        baseline = (dx, box) == (0.4, 66.4)
        full = evolve(dx, box, G, MU, 'full', END, save_profiles=baseline)
        fork = evolve(dx, box, G, MU, 'fork', END, save_profiles=baseline, checkpoint=full['checkpoint'])
        if baseline:
            np.savez_compressed(ROOT/'profiles.npz', x=full['x'],
                                initial=full['profiles'][0.], before_cut=full['profiles'][CUT],
                                coupled_final=full['profiles'][END], decoupled_final=fork['profiles'][END])
        rows.extend(summarize(run,mode,dx,box) for run,mode in ((full,'full'),(fork,'g0_after_36')))
        assert fork['rows'][-1]['walls']==2 and abs(fork['rows'][-1]['center_turns']-1)<.25
    for mode in ('left','right','zero','recede'):
        run=evolve(.4,66.4,G,MU,mode,END)
        rows.append(summarize(run,mode,.4,66.4))
        assert not run['rows'][-1]['walls']
    with (ROOT/'comparison.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
    for r in rows:
        print(r['case'],r['coordinates'],r['walls'],r['right_wall'],r['energy_B'],r['center_B_turns'])
    assert rows[0]['coordinates']==999


if __name__ == '__main__':
    main()
