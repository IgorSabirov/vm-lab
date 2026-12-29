"""Independent replay of the classical comparison 74 vs D4 with Carrier labels."""
import csv
from itertools import product
from collections import Counter
from pathlib import Path
import trajectories as tr
P=('28B','88B','A8B','2A3','8A3','AA3')
def motion(start,geo):
    state,l,p=tr.initial(tuple(int(c,16) for c in start))
    tag=l[0][1]
    result=[]
    for t in range(9):
        names=tuple(u for u,m in state)
        result.append((min(names[i:]+names[:i] for i in range(len(names))),tr.observe(state,l,p)[tag],tr.r.hx(state)))
        if t==8: break
        if geo:
            state,l,_,_=tr.evolve(state,l,p,1,Counter())
        else:
            state,l=tr.Q_route(state,l,False)
            state=tr.r.layer(state)
    return result
def run(out):
    with (out/'link.csv').open('w') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(['I','left','right','t','same_names_4_arcs','color_74','color_D4','word_74','word_D4'])
        for geo in [1,0]:
            diff=[0]*9
            match=[0]*9
            for a,b in product(P,repeat=2):
                z={(x,y):motion(a+x+b+y,geo) for x,y in product(('74','D4'),repeat=2)}
                for t in range(9):
                    aa,bb=(z[x,'74'][t] for x in ('74','D4'))
                    equal=len({rows[t][0] for rows in z.values()})==1
                    diff[t]+=aa[1]!=bb[1]
                    match[t]+=equal
                    w.writerow([geo,a,b,t,int(equal),aa[1],bb[1],aa[2],bb[2]])
            print('Link I=',geo,'same name cycles',match,'different first B colors',diff)
            if geo: assert match[:5]==[36]*5 and diff==[0]*8+[24]
if __name__=='__main__': run(Path('.'))
