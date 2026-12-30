"""Source-rate audit using the linear interpolants of the PRIMAT and LINX forward tables."""
from pathlib import Path
import csv, json, argparse, hashlib
import numpy as np
root=Path(__file__).resolve().parent
p=argparse.ArgumentParser()
p.add_argument('canonical',type=Path)
args=p.parse_args()
rx=json.loads(args.canonical.read_text())['rates']['reactions']
files=[s.split(', ') for s in (root/'small.txt').read_text().splitlines()]
assert len(files)==len(rx)==12
ref='6f7e5680614fb119d65a6c9c65a292240b27c61e'
rows=[]
tables=[]
for r,(channel,name) in zip(rx,files):
    data=(root/name).read_bytes()
    digest=hashlib.sha1(f'blob {len(data)}\0'.encode()+data).hexdigest()
    u,v,err=np.loadtxt(root/name).T
    assert len(u)==1000
    tables.append(v)
    url=f'https://github.com/CyrilPitrou/primat/blob/{ref}/primat/data/nuclear/tables/{channel}/{name}'
    for t in (0.2,0.4,0.7496782,0.8,1.0,1.3):
        a=np.interp(t,r['T9'],r['values'])
        b=np.interp(t,u,v)
        rows.append([r['id'],channel,t,a,b,100*(a/b-1),url,digest])
with (root/'table_check.csv').open('w') as f:
    out=csv.writer(f)
    out.writerow(['LINX_id','PRIMAT_id','T9','LINX_linear','PRIMAT_table_linear','100(L/P-1)','PRIMAT_url','blob_sha1'])
    out.writerows(rows)
assert abs(rows[14][5]+.013405171476410516)<1e-11
for row in rows:
    if row[2]==.7496782:print(*row[:6])
