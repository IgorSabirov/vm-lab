"""Portable snapshot of a *closed* Joint at a tick boundary. No path replay."""
import json
import math
from pathlib import Path

import numpy as np

from .identity import experiment_id, fingerprint
from .joint import Joint
from .sector import physical

FORMAT = 'joint906-closed-v1'


def _check(ok, message):
    if not ok:
        raise ValueError('checkpoint: ' + message)


def _closed(params):
    _check(isinstance(params, dict) and params.get('growth', 'closed') == 'closed',
           'only closed systems are supported')
    _check(all(isinstance(k, str) and type(v) in (str, bool, int, float, type(None))
               for k, v in params.items()), 'expected scalar constructor options')
    return Joint(**params)


def _validate(m):
    r = m.R
    _check(not m.open and r.z and r.dead == 0., 'missing or truncated wave')
    _check(np.isfinite(m.psi).all() and abs(np.vdot(m.psi, m.psi).real - 1.) < 1e-8,
           'invalid Q7 vector')
    _check(all(np.isfinite(a).all() for a in m.D), 'nonfinite druse')
    _check(all(math.isfinite(f.real) and math.isfinite(f.imag) and np.isfinite(a).all()
               for (*_, f), a in r.z.items()), 'nonfinite wave')
    _check(math.isfinite(r.observe()['ring_norm']), 'nonfinite ring norm')


def _configuration(m):
    r = m.R
    return (m.word, m.Q.radius, m.tensor, m.links, m.enabled, m.site, m.packets,
            m.k, m.h, m.order, m.pair, m.D[0].shape, r.initial, r.mask, r.kind,
            r.wr, r.engine.motion, r.engine.swap, r.mech.rate, r.mech.bits,
            physical(*r.mech.start),
            tuple(getattr(m, k, None) for k in ('k_rq', 'k_rd', 'k_qd', 'feed_site',
                                                 'reverse_d', 'bath', 'gas', 'preformed')))


def save(state, path, params, step):
    """Write a new file, preserving complex amplitudes and the signed time label."""
    _check(type(step) is int and not state.open, 'need a closed state and integer step')
    reference = _closed(params)
    try:
        _check(_configuration(reference) == _configuration(state),
               'options do not match this state')
    finally:
        reference.close()
    _validate(state)
    r = state.R
    ids, keys = {}, []
    # A NumPy scalar and a Python complex can round an otherwise identical
    # product differently. Preserve their distinction for exact continuation.
    for (n, b, w, i, f), amp in r.z.items():
        keys.append((n, b.hex(), w.hex(), ids.setdefault(i, len(ids)),
                     isinstance(amp, np.generic)))
    meta = dict(format=FORMAT, code=fingerprint(), step=step, params=params,
                experiment=experiment_id(params),
                pair=state.pair, names=r.engine.names, keys=keys,
                min_read=None if r.min_read == math.inf else r.min_read,
                last_pulse=getattr(state, 'last_pulse', None))
    raw = json.dumps(meta, allow_nan=False, separators=(',', ':')).encode()
    arrays = dict(meta=np.frombuffer(raw, np.uint8), psi=state.psi, druse=np.stack(state.D),
                  sectors=np.array([r.mech.states[i] for i in ids]),
                  field=np.array([k[-1] for k in r.z], np.complex128),
                  amp=np.asarray(list(r.z.values()), np.complex128))
    with Path(path).open('xb') as stream:
        np.savez_compressed(stream, **arrays)


def _restore_names(engine, names):
    # References in reduced name trees point strictly to earlier nodes.
    n = len(engine.start)
    _check(names[:n] == [list(v) for v in engine.names], 'different name roots')
    for i, row in enumerate(names[n:], n):
        op, *refs = row
        _check(all(type(j) is int and 0 <= j < i for j in refs), 'bad name reference')
        if op == 'pair' and len(refs) == 2:
            index = engine.join(*refs)
        elif op in ('L', 'R') and len(refs) == 1:
            index = engine.half(refs[0], int(op == 'R'))
        else:
            raise ValueError('checkpoint: unknown name operation')
        _check(index == i, 'duplicate or unreduced name')


def _restore(m, meta, z):
    r = m.R
    _check(list(m.pair) == meta['pair'], 'mismatched druse contact')
    _restore_names(r.engine, meta['names'])
    count = len(meta['keys'])
    sectors = z['sectors']
    _check(sectors.ndim == 4 and sectors.shape[1:] == (2, 256, 3)
           and sectors.dtype == np.float64 and 0 < len(sectors) <= count, 'mechanics')
    if r.mech.bits:
        scaled = np.ldexp(sectors, r.mech.bits)
        _check(np.array_equal(scaled, np.rint(scaled)) and np.max(np.abs(scaled)) < 2**52,
               'off the dyadic grid')
    ids = [r.mech.intern(x, v) for x, v in sectors]
    _check(len(set(ids)) == len(ids), 'repeated mechanical sector')
    druse, psi, field, amp = (z[k] for k in ('druse', 'psi', 'field', 'amp'))
    _check(druse.shape == (2, *m.D[0].shape) and druse.dtype == np.float64, 'druse shape')
    _check(psi.shape == m.psi.shape and field.shape == (count,)
           and amp.shape == ((count, m.Q.dim) if m.tensor else (count,))
           and all(x.dtype == np.complex128 for x in (psi, field, amp)), 'wave shape')
    m.D, m.psi = tuple(druse), psi
    r.z = {}
    seen = set()
    for (n, b, w, i, scalar), f, a in zip(meta['keys'], field, amp, strict=True):
        b, w = bytes.fromhex(b), bytes.fromhex(w)
        _check(len(n) == len(b) == len(w) > 0 and n[0] == min(n)
               and all(type(j) is int and 0 <= j < len(r.engine.names) for j in n)
               and type(i) is int and 0 <= i < len(ids)
               and max(b) < 128 and max(w) < 16, 'invalid ring key')
        key = (tuple(n), b, w, ids[i], complex(f))
        _check(key not in r.z, 'duplicate ring key')
        r.z[key] = a.copy() if m.tensor else (a if scalar else complex(a))
        seen.add(i)
    _check(len(seen) == len(ids), 'unreferenced sector')
    r.min_read = math.inf if meta['min_read'] is None else float(meta['min_read'])
    if hasattr(m, 'last_pulse'):
        m.last_pulse = meta['last_pulse']
    _validate(m)


def load(path):
    """Recover (Joint, constructor kwargs, signed step) without evolving any past step."""
    with np.load(path, allow_pickle=False) as archive:
        raw = archive['meta']
        _check(raw.dtype == np.uint8 and raw.ndim == 1, 'metadata type')
        meta = json.loads(raw.tobytes())
        _check(meta['format'] == FORMAT and meta['code'] == fingerprint(),
               'incompatible format or source fingerprint')
        _check(type(meta['step']) is int, 'step')
        _check(meta['experiment'] == experiment_id(meta['params']), 'changed parameters')
        m = _closed(meta['params'])
        try:
            _restore(m, meta, archive)
        except BaseException:
            m.close()
            raise
        return m, meta['params'], meta['step']
