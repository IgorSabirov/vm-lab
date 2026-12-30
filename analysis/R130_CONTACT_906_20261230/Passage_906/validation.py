from linear import *
from cold import cold_one,cmp
import multiprocessing,concurrent.futures
def inputs():
    for w,u,j in [('56E80','59E80',1),('539A0','593A0',0)]:
        for s in (1,-1):
            for seed in range(90841,90857):
                for start in (w,u):yield (2048,seed,s,j,start,1)
def forecast():
    K,P=make(0,*spectrum())
    pred=[]
    for n,seed,s,j,start,J in inputs():
        pred.extend(predict(0,(seed,s,j),start,'memory',K,P))
    write('forecast.csv',pred)
def actual(jobs,filename):
    with concurrent.futures.ProcessPoolExecutor(max_workers=int(os.environ.get('JOBS','6')),mp_context=multiprocessing.get_context('spawn'))as ex:
        out=[]
        for i,a in enumerate(ex.map(cold_one,jobs),1):
            out.extend(a)
            if i%32==0:print(i,flush=True)
        write(filename,out)
def compare():
    pred,ref=table('forecast.csv'),table('validation.csv')
    assert len(pred)==len(ref)==2048
    unlike=[];errors=[];pairs=[]
    for k,(a,b)in enumerate(zip(pred,ref)):
        assert all(a[f]==b[f]for f in ('seed','start','sign','k'))
        if any(a[f]!=b[f]for f in ('W','R','named','ring')):unlike.append(k)
        if a['W']==b['W']=='1':errors.append(abs(float(a['test'])-float(b['test'])))
    for i in range(0,2048,32):
        for label,d in [('pred',pred),('actual',ref)]:
            a,b=d[i:i+16],d[i+16:i+32]
            t=next((j+1 for j in range(15)if a[j]['named']==b[j]['named']),0)
            r=l=0
            if t:
                r=next((j+1 for j in range(t,16) if a[j]['named']!=b[j]['named']),0)
                l=next((j+1 for j in range(t,16) if a[j]['length']!=b[j]['length']),0)
            pairs.append(dict(source=label,seed=a[0]['seed'],sign=a[0]['sign'],w=a[0]['start'],u=b[0]['start'],meet=t,first_R=r,first_length=l))
    write('validation_cases.csv',pairs)
    print('disagreements',len(unlike),'branches',len(set(x//16 for x in unlike)),unlike[:10])
    print('largest deviation for jointly active gates',max(errors),'min abs prediction',min(abs(float(x['test']))for x in pred if x['W']=='1'))
    print('max shift',max(float(q['max_shift'])for q in ref))
    for label in ['pred','actual']:
        print(label,[sum(bool(q[f])for q in pairs if q['source']==label)for f in ('meet','first_R','first_length')])
    if unlike:
        jobs=[(4096,*list(inputs())[i][1:])for i in sorted(set(x//16 for x in unlike))]
        actual(jobs,'validation_refine.csv')
if __name__=='__main__':
    if sys.argv[1]=='predict':forecast()
    elif sys.argv[1]=='run':actual(list(inputs()),'validation.csv')
    elif sys.argv[1]=='compare':compare()
