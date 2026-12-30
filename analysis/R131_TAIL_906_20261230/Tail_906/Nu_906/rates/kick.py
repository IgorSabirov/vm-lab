"""Small physical kicks. From ref/echo/base: OPENBLAS_NUM_THREADS=1 python3 -B ../../../kick.py."""
import sys,os,shutil,tempfile,json,csv
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context
from collections import defaultdict
from fractions import Fraction as Fr
from itertools import product
import numpy as np
sys.path[:0]=[os.getcwd(),'../..']
import gate as g
import coupling as c
import engine as e
OUT=Path('../../../results')
REF=Path('../../results')
HH=(.00625,.0125)
FF=tuple([0.]+[2.**-k for k in [20,18,16,*range(14,1,-1)]])
def save(n,arr):
    with (OUT/('kick_'+n+'.csv')).open('w',newline='')as f:
        w=csv.DictWriter(f,fieldnames=list(arr[0]),lineterminator='\n');w.writeheader();w.writerows(arr)
def mechanical(extra=False):
    with tempfile.TemporaryDirectory()as tmp:
        src=Path(tmp)/'mechanics'
        shutil.copytree('mechanics',src)
        sys.path.insert(0,str(src))
        from first_winding import run as donor
        g.run=donor
        for h in HH: donor.orbit(h)
        jobs=product(HH,(FF[1:4] if extra else FF[4:-1])[::-1],range(8),donor.INPUTS)
        with ProcessPoolExecutor(int(os.getenv('KICK_WORKERS',2)),mp_context=get_context("fork"))as pool:
            data=[]
            for r in pool.map(g.trace,((f,h,j,w)for h,f,j,w in jobs),chunksize=4):
                data.append(r)
                if len(data)%128==0:
                    b=data[-128:];v=min([r for r in b if r['recordable_P']],key=lambda y:y['recordable_P'])
                    print(r['h'],r['Fkick'],sum(x['loss']==1 for x in b),sum(x['loss'] not in (0,1) or x['changes']!=x['loss'] for x in b),max(x['settled_error']for x in b),v['motif'],v['phase'],v['recordable_P'],v['first_W_P'],flush=True)
        save('extra' if extra else 'markers',data)
if __name__=='__main__' and not '--network' in sys.argv:
    if '--extra' not in sys.argv: mechanical()
    mechanical(True)
def read(fname,base=REF):
    return list(csv.DictReader((base/(fname+'.csv')).open()))
def inputs():
    global laws
    data=read('kick_markers',OUT)+read('kick_extra',OUT)+[r for r in read('gate_markers') if float(r['h']) in HH and float(r['Fkick']) in (0.,.25)]
    assert len(data)==len(HH)*len(FF)*128
    maps=defaultdict(dict)
    for r in data:
        k=float(r['h']),float(r['Fkick'])
        assert int(r['changes'])==int(r['loss']) in (0,1) and int(r['negative'])==0
        assert float(r['settled_error'])<.0008
        maps[k][r['motif'],int(r['phase'])]=r
    cuts=read('gate_cuts')
    laws={};onsets=[];diffs=[]
    for h in HH:
        prev={}
        for f in FF:
            d=maps[h,f]
            assert len(d)==128
            acts=[k for k in d if int(d[k]['loss'])]
            N=len(acts)
            sym=min(acts,key=lambda k:float(d[k]['recordable_P']))
            when=float(d[sym]['recordable_P'])
            changed=[k for k in d if prev and d[k]['loss']!=prev[k]['loss']]
            for motif,j in changed:
                k=motif,j
                diffs.append(dict(h=h,Fprev=prevf,Fkick=f,motif=motif,phase=j,old=prev[k]['loss'],new=d[k]['loss'],time_old=prev[k]['recordable_P'],time_new=d[k]['recordable_P']))
            onsets.append(dict(h=h,Fkick=f,flags=N,opened=sum(int(d[k]['loss'])for k in changed),closed=sum(int(prev[k]['loss'])for k in changed),birth_s=when,firstW_s=float(d[sym]['first_W_P']),motif=sym[0],phase=sym[1],time_last=max(float(d[k]['recordable_P'])for k in acts),settling_err=max(float(r['settled_error'])for r in d.values())))
            prev=d;prevf=f
            for s,m in product([1,-1],['M','MH','VQMH']):
                z=defaultdict(Fr)
                count=0
                for a in cuts:
                    if int(a['sign'])!=s or a['mask']!=m:continue
                    for j in range(8):
                        r=d[a['motif'],j]
                        if int(r['loss']):
                            count+=1
                            z[float(r['recordable_P'])]+=Fr(a['n'])
                ts=np.array(sorted(z),float);bs=np.array([float(z[t]/4608) for t in ts])
                laws[h,f,s,m]=(ts,bs,sum(z.values()),count,when if m!='M' else 0.)
    save('onsets',onsets);save('changes',diffs)
    return onsets,maps
def run_bbn(k):
    h,f,s,m,q,mode=k
    t,b,units,count,birth=laws[h,f,s,m]
    if mode=='start_only':
        t,b,units,count,_=laws[h,0.,s,m]
        assert t.min()>=birth
    y,kt=e.solve('A',w=.02230,q=q,table='L',law=(t,b),birth=birth,details=True)
    assert y[4]<1.e-8 and y[9]<1.e-10 and y[10]<3.e-13
    return y,t,b,units,count,birth,kt
def network():
    onsets,maps=inputs()
    old={(float(r['h']),float(r['Fkick']),int(r['sign']),r['mask'],int(r['q'])):np.array([float(r[k])for k in g.names[:4]]) for r in read('gate_bbn')if r['mode']=='kick' and r['table']=='L'}
    jobs=[(h,f,s,m,q,mode) for h,f,s,m,q,mode in product(HH,FF,[1,-1],['M','MH','VQMH'],[1600,3200],['full','start_only']) if (h==HH[0] or q==1600) and (mode=='full' or m!='M')]
    print('BBN calls',len(jobs),flush=True)
    with ProcessPoolExecutor(int(os.getenv('KICK_WORKERS',2)),mp_context=get_context("fork"))as pool:
        runs=dict(zip(jobs,pool.map(run_bbn,jobs,chunksize=3)))
    vals={};summary=[];events=[];refcheck=[]
    for k,(y,t,b,units,count,birth,kt) in runs.items():
        h,f,s,m,q,mode=k
        z=runs[h,0.,s,m,q,mode][0]
        d=1.e6*np.log(y[:4]/z[:4])
        v=dict(h=h,Fkick=f,sign=s,mask=m,q=q,mode=mode)
        r=dict(**v,accepted=count,dose_units=str(units),birth_s=birth if birth else '',age_mean_s=np.average(t,weights=b),span_s=t.max()-t.min(),**dict(zip(g.names,y)))
        r.update(dict(zip(['D','Y','Li','dNeff'],d)))
        vals[k]=d
        for i,col in enumerate(['D','Y','Li','N']): r['slope_'+col]=d[i]/f if f else ''
        summary.append(r)
        if k[:-1] in old and mode=='full':
            refcheck.append(float(max(abs(d*0.+1.e6*np.log(y[:4]/old[k[:-1]])))))
        if h==HH[0] and q==3200:
            for j,(a,w,x) in enumerate(zip(t,b,kt)):
                events.append(dict(**v,index=j,t_s=a,weight=w,T_keV=x))
    assert max(refcheck)<1.e-6
    save('bbn',summary);save('events',events)
    stats=[];qerr=[];herr=[]
    for f,s,m,mode in product(FF,[1,-1],['M','MH','VQMH'],['full','start_only']):
        if m=='M' and mode!='full':continue
        v=vals[HH[0],f,s,m,3200,mode];w=vals[HH[0],f,s,m,1600,mode];u=vals[HH[1],f,s,m,1600,mode]
        qerr.append(abs(v-w));herr.append(abs(w-u))
        p=dict(Fkick=f,sign=s,mask=m,mode=mode)
        for label,ar in [('contrast',v),('delta_q',v-w),('delta_h',w-u)]:p.update({label+'_'+a:b for a,b in zip(['D','Y','Li','N'],ar)})
        stats.append(p)
    save('precision',stats)
    flag_disagreements=[(f,w,j)for f in FF for w,j in maps[HH[0],f] if maps[HH[0],f][w,j]['loss']!=maps[HH[1],f][w,j]['loss']]
    results=dict(max_err_q=np.max(qerr,axis=0).tolist(),max_err_h=np.max(herr,axis=0).tolist(),max_delta_control=max(refcheck),controls=len(refcheck),flags_different_h=flag_disagreements,n_calls=len(runs),n_mech_new=(len(FF)-2)*128*len(HH))
    (OUT/'kick_check.json').write_text(json.dumps(results,indent=2)+'\n')
    print(results)
if __name__=='__main__':network()
def reflection():
    from arrighi_open_escape import WORDS
    comp=lambda x:x.translate(str.maketrans('12','21'))
    assert WORDS['A'][12:]+WORDS['A'][:12]==comp(WORDS['A'])
    assert all(c.E['A',-1,j]==c.E['A',1,(j+12)%24]for j in range(24))
    weights=defaultdict(Fr)
    for r in read('gate_cuts'):weights[int(r['sign']),r['mask'],r['motif']]+=Fr(r['n'])
    coeff=[]
    for (s,m,w),v in sorted(weights.items()):
        partner=weights[-s,m,comp(w)]
        if m!='VQMH':assert v==partner
        coeff.append(dict(sign=s,mask=m,motif=w,coeff=v,complement=comp(w),other_coeff=partner,difference=v-partner))
    save('mirror',coeff)
    data=read('kick_markers',OUT)+read('kick_extra',OUT)+[r for r in read('gate_markers')if float(r['h'])in HH and float(r['Fkick']) in (0.,.25)]
    z={(float(r['h']),float(r['Fkick']),r['motif'],int(r['phase'])):r for r in data}
    slopes=[]
    for h,f in product(HH,FF[1:]):
        for col in ('first_W_P','recordable_P'):
            vals=[];byphase=[]
            for m,j in product(sorted(set(k[2]for k in z)),range(8)):
                x=z[h,f,m,j][col];y=z[h,f,comp(m),j][col]
                if not x or not y:continue
                a,b,c0=float(x),float(y),float(z[h,0.,m,j][col])
                vals.append(((a-b)/(2*f),(a-c0)/f,abs(a+b-2*c0)/2,m,j))
            if vals:
                slope,u,d,w,j=min(vals,key=lambda t:t[0])
                slopes.append(dict(h=h,Fkick=f,point=col,n_both=len(vals),w=w,j=j,min_symmetric=slope,min_secant=min(t[1]for t in vals),max_secant=max(t[1]for t in vals),max_odd_error=max(t[2]for t in vals)))
    save('secants',slopes)
if __name__=='__main__':reflection()
def jump_bracket():
    # Secondary check selected after noticing a jump in confirmation time.
    data=[]
    with tempfile.TemporaryDirectory() as tmp:
        if not hasattr(g,'run'):
            src=Path(tmp)/'mechanics'
            shutil.copytree('mechanics',src)
            sys.path.insert(0,str(src))
            from first_winding import run as donor
            g.run=donor
        for h in HH:
            a,b=2.**-14,2.**-13
            def early(f):
                r=g.trace((f,h,0,'2222'));data.append(r)
                assert r['loss']==r['changes']==1
                assert r['recordable_P']<219.3 or r['recordable_P']>219.7
                return r['recordable_P']<219.5
            assert not early(a) and early(b)
            for j in range(18):
                m=(a+b)/2
                if early(m): b=m
                else: a=m
            assert not early(a) and early(b)
    save('bracket',data)
if __name__=='__main__':jump_bracket()
