"""Recover exactly the four G1 inputs and the independent 0p breakup from Druse_906."""
from pathlib import Path
from hashlib import sha256
from tempfile import TemporaryDirectory
import io,subprocess,sys
import numpy as np
from audit import INPUT_IDS

def recover(predecessor):
    root=Path(__file__).resolve().parents[1]
    out=root/'input'
    expected={f'p{i}m_vac.npz':s for i,s in enumerate(INPUT_IDS)}
    expected['p0m_vac-break.npz']='1bdb2ed537cd09b2920f7020f9c16e47f152f932cb8c39852b2d5b0317e28df2'
    out.mkdir(exist_ok=True)
    with TemporaryDirectory(dir=root) as work:
        states=Path(work)/'data'/'states'
        states.mkdir(parents=True)
        for name,digest in expected.items():
            dest=out/name
            if dest.exists():
                if sha256(dest.read_bytes()).hexdigest()!=digest:
                    raise ValueError(f'Unexpected input {dest}. Inspect it before rerunning.')
                continue
            src=predecessor/'data'/'states'/name
            if not src.is_file():
                src=states/name
                if not src.is_file():
                    subprocess.run([sys.executable,str(predecessor/'code'/'grow.py'),name[1],'m','vac'],cwd=work,check=True)
            data=src.read_bytes()
            if sha256(data).hexdigest()!=digest:
                # Druse_906 stores only endpoints for k=1,2,3. Keep thermo intact.
                with np.load(src,allow_pickle=False) as f:
                    buf=io.BytesIO()
                    np.savez(buf,**{key:(f[key][[0,-1]] if name[1]!='0' and key in ('x','v','j') else f[key]) for key in f.files})
                    data=buf.getvalue()
            if sha256(data).hexdigest()!=digest:
                raise ValueError(f'Unexpected G1 input for {name}. Check NumPy, MPI and LAMMPS versions.')
            dest.write_bytes(data)
            print('G1 SHA256 OK',name,flush=True)
if __name__=='__main__':
    recover(Path(sys.argv[1]).resolve() if len(sys.argv)>1 else Path(__file__).resolve().parents[2]/'Druse_906')
