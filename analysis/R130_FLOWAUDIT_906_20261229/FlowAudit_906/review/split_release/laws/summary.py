from pathlib import Path
from csv import DictReader,writer
from collections import defaultdict
import sys
dst=Path(sys.argv[1]);tables=defaultdict(dict)
for law in 'FYVXSG':
    rows=list(DictReader((dst/(law+'_summary.csv')).open()))
    assert len(rows)==14
    for v in rows:
        assert v['law']==law
        k=v['kappa']
        if k=='inf':
            from fractions import Fraction
            k='v='+str(Fraction(int(v['g']),int(v['b'])))
        if k=='0':k='T='+v['tagged_period']
        tables[v['word'],v['sign']][law]=k
with (dst/'laws.csv').open('w')as f:
    w=writer(f);w.writerow(['word','sign',*'FYVXSG'])
    for (z,s),r in tables.items():w.writerow([z,s,*[r[j] for j in 'FYVXSG']])
