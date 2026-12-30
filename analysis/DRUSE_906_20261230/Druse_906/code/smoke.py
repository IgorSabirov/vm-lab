"""Recreate the first 900-iteration pilot checkpoint with the published build."""
from engine import MD, T, prep, seed
import hashlib
import numpy as np

x,v=prep(seed(),1000,90600,.22)
m=MD(x,v)
for _ in range(15):
    m.run(60)
    u=m.get('v')
    m.set('v',u*np.sqrt(1+.5*(.28/T(u)-1)))
h=hashlib.sha256(m.get('x').tobytes()+m.get('v').tobytes()).hexdigest()
m.close()
assert h=='89e7a1f25f1fad5a465a170eccec0d2f536ee85cdbd7219ec06fe204e29980e0',h
print('Pilot 0.28, first 900 iterations, SHA256(x,v)',h)
