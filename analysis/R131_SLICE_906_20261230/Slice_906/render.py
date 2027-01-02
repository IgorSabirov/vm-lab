"""Build the offline, mobile-readable report from the checked CSV."""
from pathlib import Path
import csv, json,sys
where=Path(__file__).resolve().parent
def load(f):
    with (where/'data'/(f+'.csv')).open() as file:
        for row in csv.DictReader(file):
            if (row['g'],row['q'],row['scheme'],row['table'])==('160','3200','A','L'):
                yield row
curves={}
for f in ['windows','contrasts']:
    for r in load(f):
        name=r.get('name') or (r['src']+' → '+r['dst'])
        curves.setdefault(name,{})[r['model']]={channel:[float(r[p+channel])for p in ['','hot_','mid_','cold_']]for channel in ['Y','D','Li','He3']}
p=(where/'docs/template.html').read_text()
html=p.replace('@@DATA@@',json.dumps(curves,ensure_ascii=False,separators=(',',':')))
Path(sys.argv[1] if len(sys.argv)>1 else where/'Slice_906.html').write_text(html)
