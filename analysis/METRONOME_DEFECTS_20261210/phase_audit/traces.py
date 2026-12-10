"""Write time traces used to locate the first pair and its later disappearance."""
from unittest.mock import patch
import numpy as np
from audit import fields, prepare, write_csv

cases = [('shift_0',15,'shift',0),('shift_pi',15,'shift',np.pi),
         ('no_b_kink_pi',15,'background',np.pi),('transient',18,'shift',0),
         ('kinks',20,'shift',0),('antikink',20,'anti',0)]
rows=[]
for label,g,kind,value in cases:
    with patch.object(fields,'initial',lambda x,m:prepare(x,kind,value)):
        result=fields.evolve(.4,66.4,g,.4,'full',40.)
    for r in result['rows']:
        rows.append(dict(case=label,t=r['t'],EB=r['EB'],Eint=r['Eint'],O=r['O_integral'],
                         max_local_O=r['overlap'],walls=r['walls'],rightmost=r['wall'],center=r['center_turns']))
write_csv('traces.csv', rows)
