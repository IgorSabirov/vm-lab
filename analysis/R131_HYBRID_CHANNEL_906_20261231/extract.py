"""Reproduce the included slices from their parent archives or checked copies."""
import csv, sys, zipfile, io, hashlib
from pathlib import Path
out=Path(__file__).resolve().parent/'in'
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def save(name,lines):
    with open(out/name,'w',newline='') as f:
        csv.writer(f,lineterminator='\n').writerows(lines)
def trace(folder):
    cases=Path(folder)
    def rows(name):
        with open(cases/name,newline='') as f: yield from csv.DictReader(f)
    grouped={}
    for r in rows('micro.csv'):
        k=(r['word'],int(r['sign']),r['lower'],int(r['vq'])+8*int(r['wr'])+32*int(r['field']),int(r['cut']))
        if k[2:4] not in {('000',0),('328',59),('B20',59),('328',24),('B20',24)}:continue
        g=grouped.setdefault(k,{})
        j=int(r['j'])
        assert j not in g
        g[j]=[float(r[t]) for t in ('trigger','splits','M','length')]
    assert len(grouped)==480
    def serial(t):
        return str(int(t)) if t.is_integer() else str(t)
    save('micro.csv',[['word','sign','lower','v','cut']+[str(j)+'_'+x for j in range(9) for x in ('p','S','merges','N')]]+[[*k,*[serial(t) for i in range(9) for t in g[i]]] for k,g in sorted(grouped.items())])
    selected=set(int(r['id']) for r in csv.DictReader(open(out/'labels.csv')) if r['label']!='zero')
    for name in ('history','yields'):
        a=[r for r in rows(name+'.csv') if int(r['id']) in selected]
        save(name+'.csv',[list(a[0])]+[list(r.values()) for r in a])
    a=[r for r in rows('cuts.csv') if int(r['mask'])==63]
    save('cuts.csv',[list(a[0])]+[list(r.values()) for r in a])
    save('trace.sha256',[[sha(cases/x)+'  '+x] for x in ['micro.csv','cuts.csv','history.csv','yields.csv']])
def stage4(file):
    with zipfile.ZipFile(file) as z:
        def rows(name):
            raw=z.read('BBN_Sign_906_Stage4/results/'+name+'.csv')
            return list(csv.DictReader(io.StringIO(raw.decode())))
        g=rows('grid')
        assert len(g)==15110
        assert all(abs(float(r['logBA'])-float(r['logB0'])+float(r['logA0']))<1e-11 for r in g)
        grid=[r for r in g if (r['pair'],r['Dset'],r['He'],r['Li'])==('memory','D12','LBT','omit') and r['mode'] in ['joint','pooled','mean','cloud0']]
        b=rows('bounds')
        t=rows('direct_transfer')
        rev=rows('quadrature')
        assert max(abs(float(a['TV_bound'])-float(c['TV_bound'])) for a,c in zip(rev[::2],rev[1::2])) < 1e-7
        maxrow=max(b,key=lambda r:float(r['power_upper']))
        chosen=[r for r in b if (r['pair'],r['dataset'],r['condition'])==('memory','D12','primary')]
        for name,x in [('grid',grid),('bounds',[maxrow,*chosen]),('direct',t)]:
            save('stage4_'+name+'.csv',[list(x[0])]+[list(r.values()) for r in x])
    (out/'stage4.sha256').write_text(sha(file)+'  '+Path(file).name+'\n')
if __name__=='__main__':
    trace(sys.argv[1])
    if len(sys.argv)>2:stage4(sys.argv[2])
