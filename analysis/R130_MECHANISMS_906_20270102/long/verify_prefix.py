"""Validate LongG906's sweep table with paired S+, S-, G+, G- increments."""
import hashlib
from pathlib import Path
import sys
import numpy as np


def sha(a):
    return hashlib.sha256(a.tobytes(order='C')).hexdigest()


def validate(path, raw=None):
    batches = 1 if raw else 256
    a = np.loadtxt(path, delimiter=',', skiprows=1, dtype='<i4')
    assert a.shape == (batches*1024, 9)
    assert np.all(a[:, 0] == 906003) and np.all(a[:, 1] == 16384)
    assert np.all(a[:, 2] == np.arange(len(a))//1024)
    assert np.all(a[:, 3] == 4) and np.all(a[:, 4] == 1+np.arange(len(a))%1024)
    prefix = a[:, 5:].reshape(batches, 1024, 4)
    if raw is not None:
        x = np.fromfile(raw,dtype='<i4').reshape(4,4,8192)
        assert x.min() >= -32768 and x.max() < 32768
        assert sha(x.astype('<i2')) == 'a0534460b32f8478c9c5445622f90b6ce4af9b0395654ffa6dbded22edb7188b'
        np.testing.assert_array_equal(x.sum(axis=0)[:,:1024].T, prefix[0])
        assert sha(prefix) == '4bca3637c15bbf452fa7ccde89fc30b9d5083390532374cc90956362e6332459'
    else:
        assert sha(prefix) == '61e6c6dfaf672fba3a66ea52cf22409f28edf6f732208a1d9b272109927575b2'
    print('Prefix OK', prefix.shape, sha(prefix))


if __name__ == '__main__':
    validate(*map(Path,sys.argv[1:]))
