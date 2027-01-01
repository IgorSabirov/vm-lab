"""Forecast entire November trajectories after the first state free of mergers."""
import csv,gzip,hashlib,json,sys,io
from pathlib import Path
from law import readings,calendar
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'inputs/author'))
import verify
out=Path(sys.argv[1])/'curves'
out.mkdir()
summary=[]
ref=json.loads((root/'inputs/author/november_curves.json').read_text())
for z in ref['uniform_runs']:
    seed=z['seed']
    base=root/'inputs/curves'/f'uniform_{seed}_forward'
    data=gzip.decompress(Path(str(base)+'.csv.gz').read_bytes())
    assert hashlib.sha256(data).hexdigest()==z['uncompressed_csv_sha256']['forward']
    rows=list(csv.DictReader(io.StringIO(data.decode())))
    assert len(rows)==4097
    w=json.loads(gzip.decompress(Path(str(base)+'_words.json.gz').read_bytes()))['initial']
    cur=verify.labelled(w)
    m=0
    def state():
        return tuple(int(a is not None)+2*int(b is not None) for a,b in cur)
    while True:
        w=state()
        if not any(x==1 and w[(i+1)%len(w)]==2 for i,x in enumerate(w)):
            break
        assert len(w)==int(rows[m]['L'])
        cur,merged=verify.step(cur)
        assert merged==int(rows[m]['merge_next'])
        m+=1
    clocks=readings(w)
    events=calendar(clocks,4096-m)
    L=len(w)
    report=dict(seed=seed,p=z['n_a'],q=z['n_b'],m=m,Lm=L,word=''.join(map(str,w)),points=4097-m,
                splits_checked=4096-m,repeat_forecasts=0,errors=0)
    hist={}
    with (out/f'{seed}.csv').open('w',newline='') as f:
        writer=csv.writer(f)
        writer.writerow(['t','L_ref','L_forecast','delta','splits_ref','splits_forecast','delta_splits'])
        for t in range(m,4097):
            r=rows[t]
            assert t==int(r['t']) and int(r['n_f'])==0
            diff=L-int(r['L'])
            if t<4096:
                pairs=events.get(t-m,[])
                split=len(pairs)
                ds=split-int(r['split_next'])
                for pair in pairs:
                    times=hist.setdefault(pair,[])
                    if len(times)>1:
                        assert 2*times[-1]-times[-2]+len(clocks)==t
                        report['repeat_forecasts']+=1
                    times.append(t)
                writer.writerow([t,r['L'],L,diff,r['split_next'],split,ds])
                L+=split
            else:
                writer.writerow([t,r['L'],L,diff,'','',''])
                ds=0
            report['errors']+=int(bool(diff or ds))
    assert report['errors']==0,report
    report.update(final_L=L,distinct_pairs=len(hist),total_pairs=len(clocks))
    summary.append(report)
print(json.dumps([{k:v for k,v in r.items() if k!='word'} for r in summary],indent=2))
(out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
