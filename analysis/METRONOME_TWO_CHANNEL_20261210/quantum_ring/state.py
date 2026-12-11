"""Reconstruct the archived physical wavepacket independent of eigenvector gauge."""
from pathlib import Path
import csv
import numpy as np
from model import Model

ROOT = Path(__file__).resolve().parent
L = 16
labels = np.arange(2**L)
z = (1 - 2*((labels[:,None] >> np.arange(L)) & 1)).astype(float)

def load():
    summary = next(csv.DictReader((ROOT/'triple_4_8_summary.csv').open()))
    rows = list(csv.DictReader((ROOT/'triple_4_8_levels.csv').open()))
    kappa, h = float(summary['kappa']), float(summary['h'])
    model = Model(L)
    model.h = h
    model.invariant_solver = True
    states, energies = {}, {}
    for m in (6,7,8):
        spec, vec = model.solve(m,-1,kappa)
        for row in [r for r in rows if int(r['m'])==m]:
            j = int(np.argmin(abs(spec-float(row['E']))))
            assert abs(spec[j]-float(row['E'])) < 1e-8
            key = row['branch'],m
            states[key] = model.expand(m,-1,vec[:,j])
            energies[key] = spec[j]
    keys = sorted(states)
    U = np.column_stack([states[key] for key in keys])
    E = np.array([energies[key] for key in keys])
    pair = model.pair[model.orbit]
    d = model.d[model.orbit]
    dk = 2*np.pi/L
    ph = model.phase[model.orbit]*np.exp(1j*dk*model.shift.astype(float))
    def project(f):
        return U.conj().T @ (f[:,None]*U)
    Z = project(pair*ph)
    near = project(pair*(d<=4)*(abs(np.angle(ph))<2.1*dk)*(abs(ph)>.5))
    amp = np.ones(6,complex)
    for i in [0,3]:
        amp[i+1] = 1.5*np.exp(1j*np.angle(Z[i+1,i]))
        amp[i+2] = .55*abs(Z[i+1,i]/Z[i+2,i+1])*np.exp(1j*np.angle(amp[i+1]*Z[i+2,i+1]))
        amp[i:i+3] /= np.linalg.norm(amp[i:i+3])
    amp[3:] *= np.exp(-1j*np.angle(amp[:3].conj() @ near[:3,3:] @ amp[3:]))
    amp /= np.sqrt(2)
    assert np.max(abs(U[::-1]+U)) < 1e-10
    assert abs(np.sum(abs((U@amp)[pair])**2)-.3012809773473) < 1e-8
    return U,E,amp,model,kappa,h
