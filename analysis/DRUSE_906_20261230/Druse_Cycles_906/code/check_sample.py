"""Verify two fresh LAMMPS endpoints and five probes against the archived NPZ digests."""
from pathlib import Path
from hashlib import sha256
root=Path(__file__).resolve().parents[1]
digests={p:h for h,p in (line.split('  ',1) for line in (root/'ORIGINAL.sha256').read_text().splitlines())}
paths=['data/0p/run.npz','data/0p0/run.npz']+['probes/0p/'+k+'.npz' for k in ('same','cross','zero','half','quarter')]
for path in paths:
    if sha256((root/path).read_bytes()).hexdigest()!=digests[path]:
        raise ValueError(f'NPZ digest mismatch at {path}. Compare array hashes and numerical environment.')
print('Matched 2 nodes and 5 probes')
