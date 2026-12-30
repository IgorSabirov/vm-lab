"""Unmodified PRIMAT kernel packaged with this study, setup using frozen LINX ordering."""
from pathlib import Path
import json
from .vendor.network_builder import compile_network, check_conservation, NetworkKernels
SPECIES=['n','p','d','t','He3','a','Li7','Be7']
def get_kernel(doc=None):
    if doc is None:
        doc=json.loads((Path(__file__).resolve().parent.parent/'ref/echo/base/data/canonical.json').read_text())
    assert SPECIES==doc['rates']['species']
    def side(s):return {SPECIES.index(k):v for k,v in s.items()}
    raw=[({0:1},{1:1})]+[(side(r['reactants']),side(r['products'])) for r in doc['rates']['reactions']]
    c=compile_network(raw,8)
    check_conservation(c,[1,0,1,2,1,2,4,3],[0,1,1,1,2,2,3,4],weak_indices=(0,))
    return NetworkKernels(c,numba=False)
