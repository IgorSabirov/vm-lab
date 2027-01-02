"""Independent mean-field runs, then external reading. Never called by the step."""
from itertools import combinations
import json
import math
from pathlib import Path
import numpy as np
from . import druse, readout
from .identity import VERSION, experiment_id, fingerprint
from .joint import Joint

WORDS = tuple(''.join(w) for w in combinations('1234567', 3))
RING = ('upper','lower','mask','cut','width','probe','seed','rate','bits','motion','swap')
TOL = 1.e-9


def prepare(model, q_wait=0, d_wait=0):
    """Free evolution before coupling. Preserve the identity of the original D pair."""
    if model.open or model.tensor:
        raise ValueError('preparation requires closed mean field')
    for a in range(abs(q_wait)):
        model.psi = model.Q.evolve(model.psi, math.copysign(model.packets/80, q_wait))
    for a in range(abs(d_wait)):
        model.D = druse.advance(model.D, 1 if d_wait > 0 else -1, model.h)


def record(params, steps=8, words=WORDS, q_wait=0, d_wait=0):
    """Return one protocol. Keep every mask, step and word, even if the door stays shut."""
    if (steps < 1 or not words or len(set(words)) != len(words)
            or any(w not in WORDS for w in words)):
        raise ValueError('choose positive steps and distinct three-site Q7 words')
    if {'links','word'} & params.keys():
        raise ValueError('the scan controls links and words')
    protocol = dict(model=params, steps=steps, words=list(words), q_wait=q_wait,
                    d_wait=d_wait, masks=list(readout.MASKS), signs=[-1, 1])
    runs = []
    for sign in (-1, 1):
        for word in words:
            for links in readout.MASKS:
                model = Joint(word=word, links=links, **params)
                try:
                    prepare(model, q_wait, d_wait)
                    row = dict(word=word, sign=sign, links=links, pair=list(model.pair),
                               initial_q=model.Q.occupation(model.psi, model.site),
                               initial_edge=model.Q.edge(model.psi), ticks=[])
                    for _ in range(steps):
                        model.tick(sign)
                        error = float(abs(np.vdot(model.psi, model.psi).real - 1))
                        if not math.isfinite(error) or error > 1.e-8:
                            raise ArithmeticError('Q7 norm')
                        row['ticks'].append(dict(**model.last_pulse, lengths=readout.lengths(model.R),
                                                 edge=model.Q.edge(model.psi), q_error=error))
                    runs.append(row)
                finally:
                    model.close()
    return dict(version=VERSION, fingerprint=fingerprint(), experiment=experiment_id(protocol),
                protocol=protocol, runs=runs)


def _rows(data, sign):
    spec = data['protocol']
    obs = [r for r in data['runs'] if r['sign'] == sign]
    rows = {(r['word'], r['links']): r['ticks'] for r in obs}
    keys = [(w, m) for w in spec['words'] for m in readout.MASKS]
    if len(rows) != len(obs) or set(rows) != set(keys):
        raise ValueError('missing or duplicate word/mask')
    v = [rows[key] for key in keys]
    if any(len(x) != spec['steps'] or any(p['sign'] != sign for p in x) for x in v):
        raise ValueError('unexpected sign or missing pulses')
    return v


def analyse(data, length=4, reader=None):
    """Only post-processing. A second receiver may change colour, never the source."""
    spec = data['protocol']
    params = spec['model']
    words = spec['words']
    if (data['fingerprint'] != fingerprint() or data['experiment'] != experiment_id(spec)
            or spec['masks'] != list(readout.MASKS) or spec['signs'] != [-1,1]
            or len(data['runs']) != 8*len(words) or len(set(words)) != len(words)):
        raise ValueError('incompatible recording or protocol')
    ring = {k:params[k] for k in RING if k in params}
    initial = params.get('upper','221')
    if reader is not None:
        if len(reader) != len(initial) or any(
                any(bool(int(a,16)&b) != bool(int(c,16)&b) for b in (5,10))
                for a,c in zip(initial, reader)):
            raise ValueError('reference reader must preserve the A and B positions')
        ring['upper'] = reader
    result = dict(version=VERSION, experiment=data['experiment'],
                  read_id=experiment_id(dict(experiment=data['experiment'], reader=reader,
                                             length=length, tolerance=TOL)),
                  reader=reader, length=length, rays={})
    site = params.get('site',0)
    for sign in (-1,1):
        ticks = _rows(data, sign)
        def series(k):
            return np.array([[p[k] for p in v] for v in ticks]).reshape(len(words),4,-1)
        p0 = ticks[0][0]
        q, g, theta = map(series, ('q','g','theta'))
        if not np.allclose(p0['k_rq']*q+p0['k_rd']*g, theta, atol=1e-12, rtol=1e-13):
            raise ValueError('inconsistent pulse angles')
        measured = np.array([v[-1]['lengths'].get(length, v[-1]['lengths'].get(str(length), 0.))
                             for v in ticks]).reshape(-1,4)
        val = readout.decompose(q,g,sign,k_rq=p0['k_rq'],k_rd=p0['k_rd'],length=length,**ring)
        W = val.pop('W')
        error = float(abs(W-measured).max()) if reader in (None, initial) else None
        if error is not None and error > TOL:
            raise ArithmeticError(('failed to reproduce the recorded weight', error))
        if abs(val['I']-val['via_Q']-val['via_D']-val['read']).max() > TOL:
            raise ArithmeticError('incomplete decomposition')
        effects = {w:dict(weights=W[i].tolist(), measured=measured[i].tolist(),
                          **{k:float(v[i]) for k,v in val.items()}) for i,w in enumerate(words)}
        ranks = {}
        if len({str(site+1) in w for w in words}) == 2:
            for k in val:
                ranks[k] = readout.rank({w:row[k] for w,row in effects.items()},site,TOL)
        result['rays'][str(sign)] = dict(effects=effects, ranks=ranks, error=error,
                                        max_edge=float(series('edge').max()))
    rays = result['rays']
    result['minus_plus'] = {w:rays['-1']['effects'][w]['I']-rays['1']['effects'][w]['I']
                            for w in words}
    return result


def write(path, data):
    raw = json.dumps(data, ensure_ascii=False, allow_nan=False, separators=(',',':'))
    with Path(path).open('x',encoding='utf8') as stream:
        stream.write(raw+'\n')
