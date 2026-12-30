"""Recalculate trial endpoints directly from the saved paths, independently of the summary."""
import csv,hashlib
from pathlib import Path
from collections import defaultdict
root=Path(__file__).resolve().parent
def load(p):
    with p.open()as f:return list(csv.DictReader(f))
def write(p,fields,rows):
    with p.open('w')as f:
        w=csv.writer(f,lineterminator='\n');w.writerow(fields.split());w.writerows(rows)
def audit():
    assert hashlib.sha256((root/'FIXED.sha256').read_bytes()).hexdigest()=='9c77228218001e6139dcc4574fa054917da8f2305b313049f8ab131c64949947'
    for line in (root/'FIXED.sha256').read_text().splitlines():
        h,p=line.split();assert h==hashlib.sha256((root/p).read_bytes()).hexdigest()
    controls=[];trial=[];checks={}
    for rate in (1024,2048):
        old=root/'old'/('data' if rate==1024 else 'fine')
        orig=[r for f in sorted(old.glob('906*.csv'))for r in load(f)if r['path']=='back']
        for mode in ('free','write','read','both'):
            sub=[r for r in orig if r['mode']==mode]
            assert len(sub)==128 and all(a['echo_tags']=='1'for a in sub)
            controls.append([rate,mode,len(sub),*[max(float(a[f])for a in sub)for f in ('echo_dx','echo_dv')]])
        path=root/'trials'/str(rate)
        rows=[];calls=[];checks[rate]=[]
        for seed in [90602,*range(90731,90747)]:
            allsteps=load(path/f'paths_{seed}.csv')
            assert len(allsteps)==128
            for s,r in zip([1,-1],load(path/f'{seed}.csv'),strict=True):
                assert (seed,s)==(int(r['seed']),int(r['sign']))
                assert float(r['delta_v'])>0 and max(float(r['max_dp']),float(r['abs_dK']))<1.e-10
                cur={}
                for read in (0,1):
                    for keep in (0,1):
                        st=[x for x in allsteps if (int(x['sign']),int(x['future_read']),int(x['keep']))==(s,read,keep)]
                        assert [int(x['k'])for x in st]==list(range(1,17))
                        cur[read,keep]=st
                        assert next(x['k']for x in st if x['active']=='1')==r['fork']
                        assert st[int(r['fork'])-1]['swap']==r['common_swap']
                        checks[rate]+= [(x['word'],x['length'],x['active'],x['swap']) for x in st]
                    u,v=cur[read,1],cur[read,0]
                    first=lambda key:next((a['k']for a,b in zip(u,v)if a[key]!=b[key]),'')
                    kw,kl=first('word'),first('length')
                    assert first('swap')==kw
                    if not read:
                        assert kw==kl==r['no_read_word']==r['no_read_length']==''
                    else:
                        assert (kw,kl)==(r['first_word'],r['first_length'])
                        if kw:
                            assert int(kw)>int(r['fork'])
                            assert float(u[int(kw)-1]['radial_test'])*float(v[int(kw)-1]['radial_test'])<0
                        if kl:assert int(kl)>=int(kw)+(2 if s==1 else 0)
                if seed!=90602:rows.append(r)
        for sign in ('1','-1','all'):
            group=[x for x in rows if sign=='all'or x['sign']==sign]
            counts=[sum(bool(x[k]) for x in group)for k in ('fork','first_word','first_length','no_read_word','no_read_length')]
            trial.append([rate,sign,len(group),*counts,max(float(x['max_dp'])for x in group),max(float(x['abs_dK'])for x in group)])
    assert checks[1024]==checks[2048]
    write(root/'echo_archive.csv','rate mode matched max_dx max_dv',controls)
    write(root/'new_summary.csv','rate sign n forks word_changes length_changes word_changes_no_R length_changes_no_R max_dp abs_dK',trial)
    print('Checked',len(checks[2048]),'step records per grid')
    for r in trial:print(*r)
if __name__=='__main__':audit()
