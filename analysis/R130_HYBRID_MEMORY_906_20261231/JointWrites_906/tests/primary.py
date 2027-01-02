"""Standalone four-way replay using the archived labelled implementation."""
from lineage import *
from math import sin
import cmath
w='0000000000AA0000555555AA'
s=-1
states=[start(w)]*4
names4=['00','10','01','11']
controls={15:'A5',16:'A4'}
history=[]; initials={}; delta=0j
f=open("tests/first.csv","w")
table=csv.writer(f,lineterminator='\n')
table.writerow('k choices preI I E N_after_I T J1 S1 drive'.split())
for k in range(16+73):
    cur=[]
    for i,x in enumerate(states):
        z=L(x,s)
        if k in controls and (i & (1<<(k-15))):
            a=controls[k]
            c,b=locate(x,a)
            assert b and (c==3)!=(locate(z,a)[0]==3)
            z=recolour(z,a,FREE[c])
        if k==16:initials[i]=z
        u=Q(z,s)
        y,op=I(u)
        T=sum(bool(a[1] and b[1]) for a,b in u)
        o=Counter(t[0] for t in op)
        E=T-o['S1']+o['J1']
        drive=len(u)-len(y)
        cur.append((op,E,len(y),drive,z))
        states[i]=y
        table.writerow([k,names4[i],word(u),names(op),E,len(y),T,o['J1'],o['S1'],drive])
    history.append(cur)
    delta=cmath.exp(1j)*delta+(cmath.exp(1j)-1)*(cur[3][3]-cur[0][3])/2
    if k==51: print('abs(delta alpha) after 36',abs(delta))
    if k in (51,52,87,88):
        print('k',k,'tagged postL return',[canonical(cur[i][4])==canonical(initials[i]) for i in [0,3]])
f.close()
for i in [1,2,3]:
    for j,key in enumerate(['I','E','N','drive']):
        print(names4[i],key,next((k for k,h in enumerate(history) if h[0][j]!=h[i][j]),None))
assert all(x[0][1]==x[3][1] for x in history)
for i in [0,3]:
    assert canonical(history[88][i][4])==canonical(initials[i])
    assert canonical(word(history[52][i][4]))==canonical(word(initials[i]))
print('E from k=16', ''.join(str(h[0][1]) for h in history[16:52]))
print('Different I', [k for k,h in enumerate(history[:52]) if h[0][0]!=h[3][0]])
