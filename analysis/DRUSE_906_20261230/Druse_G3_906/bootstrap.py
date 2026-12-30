"""Rebuild the G2 → G3 input bridge from the previous simulation's full arrays."""
from pathlib import Path
import argparse
import shutil
import numpy as np

ROOT = Path(__file__).resolve().parent
BRANCHES = {
    'raw': 'states/d0m_vac_1_raw',
    'rot': 'states/d0m_vac_1_rot',
    'half': 'half/d0m_vac_1_raw',
    'newbath': 'newbath/d0m_vac_1_raw',
    'shuffle': 'states/d0m_vac_1_shuffle',
}
FIXED = ['states/p0m_vac', 'states/p0m_vac-ids', 'states/p0m_vac-break',
         'states/d0m_vac_0_raw', 'pulse/with', 'pulse/without']


def transfer(parent, target):
    data = parent / 'data'
    needed = [Path(name + '.npz') for name in FIXED + list(BRANCHES.values())]
    missing = [str(file) for file in needed if not (data / file).is_file()]
    if missing:
        raise FileNotFoundError("Rebuild Druse_906 with full frames first. Missing: " + ", ".join(missing))
    with np.load(data/'states/p0m_vac.npz') as p, np.load(data/'states/p0m_vac-ids.npz') as i:
        bridge = {'px': p['x'][[0, -1]], 'old': p['old'], 'pid': i['pid'], 'i1': i['i1']}
    for kind, rel in BRANCHES.items():
        with np.load(data/(rel+'.npz')) as q:
            if not np.array_equal(q['j'], np.arange(0, 276, 25)):
                raise ValueError(f"{rel} requires all 12 G2 frames. Run Druse_906 simulation before Druse_G3_906.")
            bridge[kind+'_x'] = q['x']
            bridge[kind+'_j'] = q['j']
    for file in needed:
        dest = target/'du/data'/file
        dest.parent.mkdir(exist_ok=True, parents=True)
        shutil.copyfile(data/file, dest)
    archive = target/'g3/ancestor/inputs.npz'
    archive.parent.mkdir(exist_ok=True, parents=True)
    np.savez_compressed(archive, **bridge)
    print(f"Rebuilt {len(needed)} source arrays and ancestor/inputs.npz from {parent.name}")


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('parent', nargs='?', type=Path, default=ROOT.parent/'Druse_906')
    transfer(ap.parse_args().parent.resolve(), ROOT)
