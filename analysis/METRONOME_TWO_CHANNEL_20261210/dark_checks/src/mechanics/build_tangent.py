"""Keep the tangent force law identical to the upstream law; change only its scalar type."""
from pathlib import Path
root=Path(__file__).resolve().parent
src=(root/'engine/dynamics.cpp').read_text()
equations=src[src.index('struct System {'):src.index('State deriv(')]
equations=equations.replace('double','Dual').replace('State','DState')
for f in ('sin','cos','tanh'):
    equations=equations.replace('std::'+f+'(',f+'(')
(root/'differentiated.inc').write_text(equations)
