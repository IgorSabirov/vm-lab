import json,sys,csv,math
from pathlib import Path
src=Path(__file__).resolve().parents[1]/'inputs/board'
fields=json.loads((src/'history_census.json').read_text())['depths']
marks=json.loads((src/'marks.json').read_text())['counts']
with (Path(sys.argv[1])/'board.csv').open('w') as f:
    w=csv.writer(f);w.writerow('depth encoding histories outcomes history_bits retained_bits missing_bits'.split())
    for j,row in fields.items():
        n=row['starts']
        for k,hist in row['histories_per_field'].items():
            assert sum(int(a)*b for a,b in hist.items())==n
            loss=math.fsum(int(a)*b*math.log2(int(a)) for a,b in hist.items())/n
            w.writerow([j,k+'bit_edge',n,sum(hist.values()),math.log2(n),math.log2(n)-loss,loss])
        assert marks[j]['unoriented_face']['distinct_fields']==n
        w.writerow([j,'face',n,n,math.log2(n),math.log2(n),0])
