"""Bundle the eight measured trajectories into the stand-alone report."""
from pathlib import Path
import json
home=Path(__file__).resolve().parent
data=json.loads((home/'results/read_delay.json').read_text(encoding="utf-8"))
for sign,part in data.items():
    for name,d in part.items():
        assert len(d['joint'])==len(d['free'])+int(sign=='1')
        assert len(d['joint'][-1][1])!=len(d['joint'][-1][3])
        assert all(row[1]==row[3] for row in d['joint'][:-1])
        assert d['free'][-1][3]!=d['free'][-1][4]
        assert all(row[3]==row[4] for row in d['free'][:-1])
source=(home/'report.template').read_text(encoding="utf-8")
assert source.count('@@VIEWER@@')==1
print(source.replace('@@VIEWER@@',json.dumps(data,separators=(',',':'))),end='')
