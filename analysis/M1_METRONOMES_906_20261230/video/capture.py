import csv,json,math,hashlib
from pathlib import Path
def rows(file):return list(csv.DictReader(open('reference/'+file+'.csv')))
def snapshot(rows,tm):
    obs=[r for r in rows if float(r['end_s'])==tm]
    assert len(obs)==20
    return [math.degrees(math.atan2(float(r['Im']),float(r['Re']))) for r in obs]
def make():
    a=rows('angles');params=rows('parameters')
    times=sorted({int(float(r['decision_s'])) for r in params})
    assert times==list(range(30,217,3))
    def weights(t):
        d={r['model']:[float(r[i]) for i in ['beta_self','Gsin','Gcos','Bsin','Bcos']] for r in params if float(r['decision_s'])==t}
        assert set(d)=={'group','both','self'}
        return d
    start=lambda t:[snapshot(a,i) for i in range(t-6,t+1,3)]
    ds={'weights':{t:weights(t) for t in [30,90,216]},'initial':start(9)}
    Path('standalone/record.json').write_text(json.dumps(ds,separators=(',',':')))
    Path('reference/jobs.json').write_text(json.dumps([{'time':t,'weights':weights(t),'initial':start(t)} for t in times],separators=(',',':')))
if __name__=='__main__':make()
