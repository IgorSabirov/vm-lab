import csv,collections,sys
from pathlib import Path
from statistics import mean
def rd(s):
    return list(csv.DictReader(open('out/'+s+'.csv')))
def group(rows,*fields):
    a=collections.defaultdict(list)
    for r in rows:a[tuple(r[f] for f in fields)].append(r)
    return a
def save(s,x):
    with open('out/'+s+'.csv','w') as f:
        w=csv.DictWriter(f,fieldnames=list(x[0]));w.writeheader();w.writerows(x)
def shell():
    a=rd('decode')
    for key,z in group(a,'mode','kind').items():
        print(key,len(z),'reuse',sum(int(r['repeat']) for r in z),'position D same new3 F all')
        for cut in (.15,.3,.45):
            q=[r for r in z if float(r['site_error'])<=cut]
            print(cut,len(q),*[sum(int(r[k]) for r in q) for k in ('oriented','order_ok','new3')],sum(r['class_id']=='1' for r in q),sum(float(r['max_err'])<=cut for r in z))
    W=rd('wells')
    print('opt failures',sum(r['ok']=='0' for r in W))
    for s,rep in [('local','orient'),('gas','rep')]:
        A=rd(s)
        print(s,'drift',max(float(r['drift']) for r in A if r['drift']!='nan'))
        for key,z in sorted(group(A,'kind',rep).items()):
            rows=list(group(z,'tag','match').values())
            def D(r,eps=.30,local=False):
                return float(r['local_error' if local else 'site_error'])<=eps and int(r['new3']) and int(r.get('new_neighbors',12))==12
            def F(r):return float(r['site_error'])<=.3 and r['class_id']=='1' and int(r.get('new_neighbors',12))==12
            live=[l for l in rows if len(l)==11]
            print(key,len(rows),'run',len(live),'init D,F',sum(D(l[0]) for l in rows),sum(F(l[0]) for l in rows),'last D,F all13',sum(D(l[-1]) for l in live),sum(F(l[-1]) for l in live),sum(float(l[-1]['max_err'])<=.3 for l in live),'D rising, all, last3, loose, local',sum(not D(l[0]) and D(l[-1]) for l in live),sum(all(D(r) for r in l) for l in live),sum(all(D(r) for r in l[-3:]) for l in live),sum(D(l[-1],.45) for l in live),sum(D(l[-1],.3,True) for l in live) if s=='gas' else '-')
    for k,z in group(rd('peel'),'dt').items():
        for j in ['0','10']:
            v=[a for a in z if a['frame']==j]
            print('peel',k,j,len(v),collections.Counter((r['cls'],r['alt']) for r in v),sum(int(a['beforeD']) for a in v if a['cls']=='2'),sum(int(a['beforeF']) for a in v if a['cls']=='1'))
    for s in ['common','switch']:
        A=rd(s)
        for k,z in group(A,'frame').items():
            if int(k[0]) in [-2,-1,0,10]:summ(s,k,z)
def summ(s,k,z):
    cnt=collections.Counter()
    for key,a in group(z,'tag','b').items():
        assert len(a)==4 and sorted(int(r['j']) for r in a)==list(range(4))
        if s in ('common','switch'):assert len({r['hash'] for r in a})==1
        if s=='two':assert len({r['gas'] for r in a})==1
        cnt[''.join('D' if int(r['hitD']) else 'F' if int(r['hitF']) else '-' for r in sorted(a,key=lambda r:int(r['j'])))]+=1
    print(s,k,[(sum(int(r['hitD']) for r in a),sum(int(r['hitF']) for r in a)) for w,a in sorted(group(z,'j').items())],dict(cnt))
def two():
    out=[]
    A=rd('two')
    B=rd('direction_all')
    for k,z in group(A,'g','frame').items():
        if k[1]=='10':summ('two',k,z)
    ori={tuple(r[x] for x in ['tag','b','j','g']):r for r in B}
    R=rd('refined')
    for key,rs in group(A,'tag','b','j').items():
        T,Bb,J=key
        fin=[r for r in rs if r['frame']=='10']
        assert len(fin)==3
        dirs=[ori[key+(str(i),)] for i in [1,2,3]]
        row=dict(tag=T,b=Bb,j=J,D=''.join(r['hitD'] for r in fin),F=''.join(r['hitF'] for r in fin),
                 H=''.join(str(int(r['cls']=='2' and r['nn']=='12')) for r in fin),
                 strict=''.join(r['strict'] for r in dirs),late=int(all(r['hitD']=='1' for r in rs if int(r['frame'])>=8)),worst=max(float(r['same']) for r in dirs),
                 swap=min(float(r['swap']) for r in dirs),minmin=min(float(r['dmin']) for r in rs))
        for k,dt in [('half','0.002'),('quarter','0.001')]:
            for c in ['D','F','strict','H']:row[k+c]=''
            if Bb!='0':continue
            q=[r for r in R if r['tag']==T and r['j']==J and r['dt']==dt and r['frame']=='10']
            assert len(q)==3
            for c in ['D','F','strict','H']:
                if c!='H':row[k+c]=''.join(r['hit'+c if c!='strict' else c] for r in q)
                else:row[k+c]=''.join(str(int(r['cls']=='2' and r['nn']=='12')) for r in q)
        out.append(row)
    save('complete',out)
    for j,a in sorted(group(out,'j').items()):
        print(j,len(a),*[sum(r[c]=='111' for r in a)for c in ['D','F','strict','H']],sum(int(r['late']) for r in a))
        for c in ['D','F','strict','H']:
            print(c,[(k,sum(r[k+c]=='111' for r in a if r['b']=='0')) for k in ('','half','quarter')],[(r['tag'],r['j']) for r in a if all(r[k+c]=='111' for k in ('','half','quarter'))])
if __name__=='__main__':
    if 'two' in sys.argv:two()
    else:shell()
