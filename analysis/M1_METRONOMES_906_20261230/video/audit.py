from rhythm import *
from unseen import read28
def test():
    rows=[]
    for stream in ['w','alt']:
        ends,z,b,h,_,_,f0=fit(stream,3); group=(z.sum(1,keepdims=True)-z)/19
        e=abs(arg(z*group.conj()));m=abs(group)
        ext=read28(ends,f0,'S_extended'); G=z.mean(1)
        print(stream,'all close to anti',((m>.9)&(e>150)).sum(),'max angle',e[m>.9].max(),'largest R anti',m[e>150].max())
        for k,J,truth,p,w,_ in predict(ends,z,b,h):
            if not 105<=ends[k]<=135:continue
            sel=(m[J]>=.9)
            rows.append([stream,ends[k],abs(G[k]),abs(arg(ext[k]*G[k].conj())),len(J)*20,sel.sum(),(sel&(e[J]>=150)).sum(),e[J][sel].max() if np.any(sel) else ''])
    write('support28','signal decision_s R20 probe_error_deg train_n train_highR_n train_highR_anti_n training_max_angle_deg_at_highR',rows)
    print(rows[0])
    table=np.genfromtxt('summary.csv',delimiter=',',dtype=None,encoding='utf8',names=True)
    for period in ['all','forming','late']:
        t=table[table['period']==period]
        find=lambda q:t[t['model']==q]['MAE_deg']
        for left,right in [('group','self'),('group','hold'),('group','zero'),('both','group'),('both','zero'),('both','sham')]:
            print(period,left,right,(find(left)<find(right)).sum(),np.round(100*(1-find(left)/find(right)),1))
if __name__=='__main__':test()
