"""Recompute paired differences and verify histories, weak rates and base-grid replays."""
import argparse,csv,hashlib,json,math
from pathlib import Path
root=Path(__file__).resolve().parent
parser=argparse.ArgumentParser()
parser.add_argument('fresh_inputs',type=Path)
parser.add_argument('out',type=Path)
parser.add_argument('--archived',type=Path,default=root/'archived')
parser.add_argument('--fresh',type=Path,default=root/'fresh')
parser.add_argument('--fine',type=Path)
parser.add_argument('--fine-inputs',type=Path)
parser.add_argument('--skip-fresh',action='store_true')
args=parser.parse_args()
args.out.mkdir(parents=True,exist_ok=False)
def read(p): return json.loads(p.read_text())
def digest(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def save(file,rows):
    with (args.out/file).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
plan=read(root/'plan.json')
baseline={x['case']:x for x in csv.DictReader((root/'input/results.csv').open())}
headers={'YPBBN':'PRIMAT_native_Yp','DoH':'PRIMAT_native_D_H','Neff':'N_eff'}
datasets={}
checked=[]
networks=[]
for key,directory,src in [('archived',args.archived,root/'input'),('fresh',None if args.skip_fresh else args.fresh,args.fresh_inputs),('fine',args.fine,args.fine_inputs)]:
    if not directory: continue
    for rec in read(directory/'runs.json'):
        n=rec.get('n',1000)
        tag=rec['case']
        key2=f'{key}_{n}'
        assert rec.get('exit_code',0)==0
        data=directory/f'grid_{n}' if key=='archived' else directory
        vals=read(data/(tag+'.native.json'))
        datasets.setdefault(key2,{})[tag]=vals
        for name,expected in rec['inputs_sha256'].items():
            actual=digest(src/name)
            assert actual==expected
            other=digest(root/'input'/name) if (root/'input'/name).is_file() else ''
            checked.append(dict(series=key2,case=tag,filename=name,sha256=actual,archive_sha256=other,identical=actual==other if other else ''))
        for q,v in vals.items():
            assert math.isfinite(v)
            if key!='archived':
                output=read(src/(tag+'.json'))
                if q=='Neff':
                    assert abs(v-output['N_eff_rad'])<1e-8
                else:
                    k='Yp' if q=='YPBBN' else 'D_H'
                    lx=output['LINX'][k]
                    m=output['PRIMAT'][k]
                    networks.append(dict(series=key2,case=tag,quantity=q,LINX=lx,PRIMAT_native=v,PRIMAT_matched=m,native_minus_LINX=v-lx,relative=(v-lx)/lx,matched_minus_LINX=m-lx))
            if n==1000 and key!='fine':
                ref=float(baseline[tag][headers[q]])
                assert abs(v-ref)<=plan['tolerance_abs'][q],(key,tag,q,v,ref)
assert set(datasets['archived_1000'])==set(plan['cases'])
for key in ['archived_2000','archived_4000']+([] if args.skip_fresh else ['fresh_1000']):
    assert set(datasets[key])>=set(plan['cases'][:3]),key
if args.fine:
    required=set(plan['cases'][:3]+['half_A','half_B','equal_B'])
    assert required<=set(datasets['fine_1000'])
    for tag,row in datasets['fine_1000'].items():
        neff=read(args.fine_inputs/(tag+'.json'))['N_eff_rad']
        assert abs(row['Neff']-neff)<1e-8
    for ext in ['.csv','_weak.csv']:
        assert digest(args.fine_inputs/('pulse_A'+ext))==digest(args.fine_inputs/('equal_B'+ext)),ext
    assert datasets['fine_1000']['equal_B']==datasets['fine_1000']['pulse_A']
save('inputs.csv',checked)
if networks: save('networks.csv',networks)
diff=[]
for key,table in datasets.items():
    pairs=[('pulse_A','control_control'),('pulse_B','control_control'),('pulse_B','pulse_A'),('dust_B','dust_A'),('radiation_B','radiation_A'),('half_B','half_A'),('equal_B','pulse_A'),('half_A','control_control'),('half_B','control_control')]
    for i,j in pairs:
        if not ({i,j} <= table.keys()): continue
        for q in headers:
            x,y=table[i][q],table[j][q]
            diff.append(dict(series=key,first=i,second=j,quantity=q,first_value=x,second_value=y,first_minus_second=x-y,relative_to_second=(x-y)/y))
save('differences.csv',diff)
deltas=[]
for key,table in datasets.items():
    if key=='archived_1000':continue
    a=datasets['archived_1000']
    for tag in table:
        if tag not in a: continue
        for q in headers:
            v=table[tag][q]
            y=a[tag][q]
            deltas.append(dict(series=key,case=tag,quantity=q,value=v,archived_1000=y,shift=v-y,relative=(v-y)/y))
save('shifts.csv',deltas)
print('rows', {key:len(table) for key,table in datasets.items()})
for key in datasets:
    for q in headers:
        z=[abs(r['shift']) for r in deltas if r['series']==key and r['quantity']==q]
        if z:print(key,q,'max |shift|',max(z))
print('fresh CSV identical',sum(r['identical'] for r in checked if r['series']=='fresh_1000'),'of',sum(r['series']=='fresh_1000' for r in checked))
