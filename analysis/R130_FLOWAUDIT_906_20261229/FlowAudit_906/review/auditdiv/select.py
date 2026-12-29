"""Optional regeneration of finite checks from the prior release."""
import csv,sys
from pathlib import Path
root=Path(__file__).resolve().parent
src=Path(sys.argv[1]) if len(sys.argv)>1 else root.parent/'split_release'
tags='cohort word sign A B channel prefix lag D gcd k_gcd k_index times_exact'.split()
with (root/'selected.csv').open('w')as out:
    o=csv.writer(out,lineterminator='\n')
    o.writerow(tags)
    for r in csv.DictReader((src/'data/blind.csv').open()):
        if r['law']!='G' or r['B']=='*':continue
        n=512 if r['cohort']!='extra' else (8192 if r['word'] in ('1333','2333') and r['sign']=='1' else 1024)
        if int(r['prefix'])==n:o.writerow([r[t] for t in tags])
