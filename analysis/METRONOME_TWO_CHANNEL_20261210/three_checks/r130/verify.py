from pathlib import Path
import csv,json,random,subprocess,sys,os
from tempfile import TemporaryDirectory
import numpy as np
os.chdir(Path(__file__).resolve().parent)
sys.path.insert(0,str(Path('source').resolve()))
from gate import TETRA,make_ring,options,transport,evaluate
words=random.Random(20261211).sample(range(65536),256)+[0x1212,0x3333,0xffff]
with TemporaryDirectory() as d:
    subprocess.run(['g++','-O2','-std=c++17','audit.cpp','-o',d+'/audit'],check=True)
    result=subprocess.check_output([d+'/audit'],input='\n'.join(map(str,words)),text=True)
expected=[]
for w in words:
    ring=make_ring([int(x,16) for x in f'{w:04x}'],TETRA,0);phase=0
    for t in range(7):
        f=options(ring);pulled=transport(ring,phase,True);back=evaluate(pulled)[1]
        expected.append((w,t,len(f['height_plus']),len(back['free_plus']),len(back['height_plus']),len(back['all']),len(ring.sites)))
        if not f['free_plus']:break
        ring=transport(f['free_plus'][0],phase);phase=1-phase
assert [tuple(map(int,line.split())) for line in result.splitlines()]==expected
data=np.genfromtxt('free_0_times.csv',delimiter=',',names=True)
assert list(data['present'][1:5])==json.load(open('source/horizon.json'))['free_plus']['completed_steps_1_through_4']
cy=list(csv.DictReader(open('cycle_certificates.csv')));deg=np.loadtxt('degrees.tsv',dtype=int)
summary={}
for name in ['free_0','fixed_0','bounce_0','random_12801','random_12802','random_12803']:
    with open(name+'_times.csv') as f:rs=list(csv.DictReader(f))
    # No observation of the 51st step. Leave its conditional statistics missing.
    for r in rs:r['P0_present']=int(r['P0_survive'] or 0)+int(r['P0_die'] or 0) if r['P0_survive'] else r['P0_present'];r['all_P0_present']=int(r['all_P0_survive'] or 0)+int(r['all_P0_die'] or 0) if r['all_P0_survive'] else r['all_P0_present']
    for key in rs[-1]:
        if key not in ('t','present','mean_logP_present','all_logP_present','max_length','P0_present','all_P0_present'):rs[-1][key]=''
    with open(name+'_times.csv','w',newline='') as f:
        dw=csv.DictWriter(f,rs[0]);dw.writeheader();dw.writerows(rs)
    x=np.genfromtxt(name+'_times.csv',delimiter=',',names=True);v=x['mean_logP_present'];d=x['dead_on_next']>0
    a=np.genfromtxt(name+'_starts.csv',delimiter=',',names=True);dead=a['first_failed_step']>0;branch=a['initial_height_out']>1
    def compare(w):
        diff=x[w+'_die'][d]-x[w+'_survive'][d]
        return [int((diff>1e-13).sum()),int((diff< -1e-13).sum()),int((abs(diff)<=1e-13).sum())]
    p=deg[:,2] if name=='free_0' else deg[:,4]
    def mean_p(mask):return float(np.log2(p[mask & (p>0)]).mean()) if (mask & (p>0)).any() else None
    summary[name]=dict(S50=int(x['present'][-1]),net_rate=float((v[-1]-v[0])/50),signs_T5=compare('mean_logP'),signs_T5_all=compare('all_logP'),
        deaths_initial_branch=int((dead&branch).sum()),deaths_initial_nonbranch=int((dead&~branch).sum()),deaths_preceded_by_branch=int(np.nansum(x['preceding_branch_die'])),
        sum_conditional_choice_bits=float(np.nansum(x['choice_bits_per_success'])))
    if name=='free_0':summary[name].update(initial_mean_logP_survivors=mean_p(~dead),initial_mean_logP_dead=mean_p(dead))
    if name in ['free_0','fixed_0']:
        matching=[r for r in cy if r['policy']==name.split('_')[0]]
        cert=np.array([int(r['period'])>0 for r in matching]);assert all(int(z['word'])==i for i,z in enumerate(matching))
        np.testing.assert_array_equal([int(z['first_block']) for z in matching],a['first_failed_step'])
        summary[name].update(certified_forever=int(cert.sum()),cert_intersect_fixed_no_in=int((cert&(deg[:,6]==0)).sum()))
summary['named_oracle_rows']=len(expected)
Path('summary.json').write_text(json.dumps(summary,indent=2))
