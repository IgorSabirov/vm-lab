"""Offline report. All 98 pairs shown are actual slices, no interpolation."""
from pathlib import Path
import json,csv
base=Path(__file__).resolve().parent
with (base/'data'/'traces.csv').open()as f:
    rows={(int(r['sign']),abs(int(r['t'])),r['centres']):r for r in csv.DictReader(f)}
data={}
for s in (-1,1):
    words=('7B','DE')if s<0 else ('7B','FF')
    data[s]=[[[rows[s,0,w]['word'],rows[s,t,w]['colours'],rows[s,t,w]['Gamma']]for w in words] for t in range(49)]
template=(base/'base.html').read_text()
assert template.count('__DATA__')==1
(base/'REPORT.html').write_text(template.replace('__DATA__',json.dumps(data,separators=(',',':'))))
