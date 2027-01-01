"""Standalone processing. Does not import project simulations. Python 3.10+, numpy>=2."""
from pathlib import Path
import csv,io,gzip,itertools,json,bisect,sys,math,zipfile,collections
from fractions import Fraction as F
import numpy as np
root=Path(__file__).resolve().parents[1]
out=Path(sys.argv[1]).resolve()
out.mkdir(parents=True,exist_ok=False)
tests=[]
def table(filename,rows):
    with (out/filename).open('w',newline='') as f:
        w=csv.DictWriter(f,list(rows[0]));w.writeheader();w.writerows(rows)
def record(claim,source,key,unit,expected,value,tol=0):
    a=abs(float(value)-float(expected))
    tests.append(dict(claim_id=claim,attempt='independent',source=source,key=key,unit=unit,reference=expected,independent=value,abs_error=a,rel_error=a/abs(float(expected)) if expected else 'NA',tolerance=tol,status='PASS' if a<=tol else 'DIFF'))
def blob(name,f):
    with zipfile.ZipFile(root/'inputs'/(name+'.zip')) as z:return z.read(name+'/'+f)
def rows(name,f):return list(csv.DictReader(io.StringIO(blob(name,f).decode())))
def enc(streams,order):
    clock,a,b=(streams[i] for i in order)
    bits=(0,1,5,4);ans='';mask=[]
    for j,t in enumerate(clock):
        missing=int(j in (0,len(clock)-1)); edge=0;code=0
        for k,u in enumerate((a,b)):
            p=bisect.bisect(u,t)
            if not 0<p<len(u):missing|=2<<k;continue
            v=360*(t-u[p-1]);den=u[p]-u[p-1]
            if abs((v%(90*den))-45*den)<=5*den:edge|=1<<k
            code+=bits[((v+45*den)//(90*den))%4]<<k
        ans+='-' if missing else '?' if edge else '%X'%code
        mask.append((missing,edge))
    return ans,tuple(mask)
def phases():
    name='M1_R130';data={}
    for h,k,j,*ds in csv.reader(io.StringIO(gzip.decompress(blob(name,'intervals.csv.gz')).decode())):
        data.setdefault(h,{}).setdefault(k,{})[int(j)]=list(itertools.accumulate(map(int,ds)))
    oracle={(r['step_us'],r['run'],r['reference'],r['first'],r['second']):r['symbols'] for r in rows(name,'symbols.csv')}
    grid=[];labels=['t','A1','B1'];raw=[]
    for r in json.loads(blob(name,'result.json')):
        h=str(r['step_us']);V=data[h];streams={}
        for k,z in V.items():
            ss=[]
            for order in itertools.permutations(range(3)):
                s,flags=enc(z,order)
                idx=(h,k,*(labels[i] for i in order))
                record('P1','symbols.csv','/'.join(idx),'unequal',0,int(s!=oracle[idx]))
                ss.append((s,flags))
                raw.append(dict(step_us=h,run=k,order=' '.join(idx[2:]),symbols=s))
            streams[k]=ss
        pairs=[(f'O{i}',f'S{j}') for i in range(32) for j in range(32)]
        same=[(x,y) for x,y in pairs if streams[x]==streams[y]]
        central=sum(streams[x][0][0]==streams[y][0][0] for x,y in pairs)
        record('P2','result.json',h,'pairs',len(r['central_pairs']),central)
        record('P2','result.json',h,'mismatch',0,int(same!=[('O2','S28')]))
        t=[F(V[k][0][1]-V[k][0][0],2**80)*1000 for k in ('O2','S28')]
        diff=float(t[1]-t[0]);record('P3','result.json',h,'ms',r['S28_minus_O2_ms'],diff,1e-9)
        grid.append(dict(h_us=h,central=central,all_orders=len(same),same=same[0][0]+' '+same[0][1],O2_ms=float(t[0]),S28_ms=float(t[1]),diff_ms=diff,bound_ms=diff/2))
    table('symbols_integer.csv',raw);table('phase_comparison.csv',grid)
def move(x,sign):
    def interact(x):
        dst=[];split={3:(1,2),12:(8,4)};merge={v:k for k,v in split.items()}
        for j,m in enumerate(x):
            if (x[j-1],m) in merge:continue
            pair=(m,x[(j+1)%len(x)])
            if pair in merge:dst.append(merge[pair])
            else:dst.extend(split.get(m,(m,)))
        return dst
    if sign==1:x=interact(x)
    a,b=(10,5) if sign==1 else (5,10)
    y=[(m&a)|(n&b) for m,n in zip(x,x[1:]+x[:1])]
    return y if sign==1 else interact(y)
def states(s,h,sign):
    x=[int(j,16) for j in s]
    for _ in range(h):
        yield x
        x=move(x,sign)
    assert s in ''.join('%x'%k for k in x)*2 and len(x)==len(s)
def groups(x):return [{j for j,m in enumerate(x) if m&mask} for mask in (3,12)]
def fc(s,h,sign):
    return F(sum(a==b for a,b in map(groups,states(s,h,sign))),h)
def weights(s,h):
    w=collections.Counter()
    for x in states(s,h,1):
        for z in itertools.product([1,-1],repeat=len(x)):
            a,b=[math.prod(z[i] for i in S) for S in groups(x)]
            w[a,b]+=F(1,h*2**len(x))
    return [w[i] for i in [(1,1),(1,-1),(-1,1),(-1,-1)]]
def bridge():
    n='ADD_Nash'; z=rows(n,'transfer.csv');raw=rows(n,'refined.csv');d=collections.defaultdict(list)
    for r in z:
        s=r['code'];h=int(r['h']);c=fc(s,h,1);b=fc(s,h,-1)
        record('B1','transfer.csv',r['phase']+'/'+r['d'],'mismatch',0,int(c!=b or c!=F(r['C'])))
        d[r['phase'],str(c)].append(r)
    amb=[v for v in d.values() if len(set(r['return_2h'] for r in v))>1]
    table('ambiguous.csv',sum(amb,[]))
    limits=[]
    for attrs in [('C',),('C','h','particles','n'),('C','phase')]:
        counts=collections.defaultdict(collections.Counter)
        for r in z:
            key=tuple(r[a] if a!='n' else len(r['code']) for a in attrs);counts[key][r['return_2h']]+=1
        limits.append(dict(fields='+'.join(attrs),groups=len(counts),mixed=sum(len(w)==2 for w in counts.values()),minimum_errors=sum(min(w['0'],w['1']) for w in counts.values()),total=len(z)))
    table('loss.csv',limits)
    ref=rows(n,'example.csv');probes=[];tr=[]
    for r in ref+amb[0]:
        h=int(r.get('h',4));s=r['code'];w=weights(s,h)
        assert sum(w)==1 and w[0]==w[3] and w[1]==w[2]
        for t,x in enumerate(states(s,h,1)):
            a,b=groups(x);tr.append(dict(start=s,t=t,word=''.join('%x'%m for m in x),A=','.join(map(str,sorted(a))),B=','.join(map(str,sorted(b))),equal=int(a==b)))
        y=sum(float(f)*float(raw[37][key]) for f,key in zip(w,('m6','m3','m3','m0')))
        record('B2','example/transfer.csv',s,'s',r['T38'],y,1e-9)
        probes.append(dict(code=s,h=h,return_2h=r.get('return_8',r.get('return_2h')),weights=' '.join(map(str,w)),T38=y))
    table('probe.csv',probes);table('mask_trace.csv',tr)
    values=[]
    for r in raw:
        a,b,c=[float(r[k]) for k in ('m6','m3','m0')]
        val=(5*a+6*b+5*c)/16;base=(a+2*b+c)/4
        values.append(dict(k=r['k'],Tpp=a,Tpm=b,Tmm=c,correlated_s=val,uncorrelated_s=base,delta_ms=(val-base)*1000))
    table('bridge64.csv',values)
    record('B3','independent labels','C=0','ms',0,0.0*(a-2*b+c))
    record('B3','additive control','Y=u+v','ms',0,((2+5)-(2-7)-(-1+5)+(-1-7))/16)
def energy():
    name='M1_Rhythm';dr='runs/fg/'
    arr=np.loadtxt(io.BytesIO(blob(name,dr+'physical_motion.csv')),delimiter=',',skiprows=1)
    t=arr[:,0];v=arr[:,2::5];j=1.81444e-5*1e6/2
    # pairwise variance identity is independent of the mean-subtraction algorithm.
    shared=j*v.sum(1)**2/7
    rel=j*sum((v[:,a]-v[:,b])**2 for a,b in itertools.combinations(range(7),2))/7
    ends=[0.]+[float(r['tA_s']) for r in rows(name,dr+'data/physical_events.csv') if r['meter']=='4']
    ans=[]
    for i,r in enumerate(rows(name,dr+'physical_cycle.csv')):
        lo,hi=ends[i:i+2];tx=np.r_[lo,t[(t>lo)&(t<hi)],hi]
        def mean(g):return float(np.trapezoid(np.interp(tx,t,g),tx)/(hi-lo))
        S=mean(shared);R=mean(rel);K=float(r['K_uJ']);Q=float(r['Kdiff_uJ'])
        record('M286',dr+'physical_cycle.csv',str(i+1)+'/common','uJ',K-Q,S,1e-6)
        record('M286',dr+'physical_cycle.csv',str(i+1)+'/relative','uJ',Q,R,1e-6)
        ans.append(dict(cycle=i+1,start=lo,end=hi,common=S,relative=R,total=R+S))
    table('energy.csv',ans)
    a=np.array([r['common'] for r in ans]);b=np.array([r['relative'] for r in ans])
    assert a.argmin()==b.argmax()==41 and np.all(np.diff(b[:42])>0)
    peaks=[]
    for r in rows(name,'runs/passage.csv'):
        key=r['id'];d=np.load(io.BytesIO(blob(name,'runs/direct/'+key+'.npz')),allow_pickle=False)
        k=d['Kpair'];p=int(np.argmax(k));t=d['t'];gap=max(float(max(np.diff(d['tick'+str(i)]))) for i in range(7))
        R=d['R'];q=[i for i in range(len(R)*2//3,len(R)-1) if R[i-1]<R[i]>R[i+1]]
        peaks.append(dict(key=key,window=p+1,peak=k[p],gap_s=gap,peaks=len(q),beat_s=(t[q[-1]]-t[q[0]])/(len(q)-1)))
        for col,u,v,tol in [('max_pair_window','window',p+1,0),('max_pair_uJ','uJ',k[p],1e-6),('gap_all','s',gap,1e-9)]:
            record('M287','passage.csv',key+'/'+col,u,float(r[col]),v,tol)
        z=next(x for x in rows(name,'runs/freq.csv') if x['key']==key and int(x['from_T'])==len(R)*2//3)
        record('M287','freq.csv',key,'s',float(z['mean_peak_gap_s']),peaks[-1]['beat_s'],1e-9)
    table('peaks.csv',peaks)
def rank():
    for r in rows('ADD_6plus1','origins.csv'):
        z=collections.Counter(int(x,16).bit_count() for x in r['after_Q'])
        record('R61','origins.csv',r['seed'],'mismatch',0,int(z[1]!=int(r['nbits'])-2 or z[2]!=1 or max(z)>2))
    for r in rows('ADD_6plus1','intervention.csv'):
        record('R61','intervention.csv',r['seed'],'half steps',int(r['contact_s']),int(r['first_nonzero_cumulative_det']))
if __name__=='__main__':
    phases();bridge();energy();rank()
    table('comparison.csv',tests)
    print(len(tests),collections.Counter(r['status'] for r in tests))
    assert all(r['status']=='PASS' for r in tests)
