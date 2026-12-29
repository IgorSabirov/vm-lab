"""Repeat the complementary G branch on every synchronized input."""
import sys,csv
from pathlib import Path
here=Path(__file__).resolve().parent
review=here.parent/'review'
sys.path.insert(0,str(review))
from discover import discover
def sync():
    v={r['word'] for r in csv.DictReader((review/'result/sync.csv').open())}
    x={r['word'] for r in csv.DictReader((review/'result/syncback.csv').open())if r['laws']=='SXG'}
    return v,x
def run(fname):
    v,x=sync()
    print('groups',len(v),len(x),len(v&x),flush=True)
    with open(fname,'w') as f:
        o=csv.writer(f); o.writerow('word sign search_steps attempts anchor_step anchor_t block_steps g b d h mode value'.split())
        for w,s in [(w,-1)for w in sorted(v)]+[(w,1)for w in sorted(x)]:
            b=discover(w,s,'G',32768)
            print(w,s,b,flush=True)
            o.writerow((w,s,*b));f.flush()
if __name__=='__main__':run(sys.argv[1])
