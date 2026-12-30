"""Validate every surviving match on N=8 using labelled lists and integer fractions."""
from aliases import *
def bits(w,s):
    z=dense.parse(w);a=[]
    for t in range(16):
        z,k=row(z,s);a.append(int(2 in k[2]))
    return ''.join(map(str,a))
def code(w,s):
    a=bits(w,s);idx=3
    return a[:5],int(a[idx:idx+2]!="00")
def classify(base):
    data=list(csv.DictReader(open(base/'all8.csv')))
    assert len(data)==17
    final=[];kept=Counter();targets=set();twins=defaultdict(set)
    for r in data:
        a,b,s=r['target'],r['confounder'],int(r['sign'])
        assert weight(a)=='2222' and weight(b)!='2222'
        k,j,h,q,d=compare(a,b,s)
        assert j==0 or (s<0 and j>11)
        A,x=code(a,s);B,y=code(b,s)
        if j==0:
            assert k in (4,8) and not h and x==1 and y==0
            h0,period=clock(a,b,s);assert h0!=None and period==8
            kept[s]+=1;targets.add(a);twins[s].add((a,b))
            assert min(A.find('1')if '1'in A else 5,B.find('1')if '1'in B else 5)<5
        else:assert j<=16 and s<0
        final.append([s,a,b,weight(b),k,j,A,B,x,y])
    assert len(targets)==6 and kept=={1:6,-1:6}
    assert all(len({w[i:]+w[:i]for w in [a,''.join(format(verify.m(y,x),'X')for x,y in verify.parse(a)[::-1])]for i in range(8)})==16 for a in targets)
    assert twins[1]==twins[-1] and len({b for a,b in twins[1]})==6
    assert len({verify.orbit(verify.parse(w)) for pair in twins[1] for w in pair})==12
    for a,b in twins[1]:
        assert len({w[i:]+w[:i] for w in [b,''.join(format(verify.m(y,x),'X')for x,y in verify.parse(b)[::-1])]for i in range(8)})==16
        assert clock(a,b,1)==clock(a,b,-1)
    assert Fraction(192,16**8)==Fraction(3,67108864)
    with open(base/'cert8.csv','w')as f:
        w=csv.writer(f,lineterminator='\n');w.writerow('sign state twin twin_weight return first_profile_difference flags_state flags_twin bit_state bit_twin'.split());w.writerows(final)
    print('N=8 entire alphabet, 17 candidates beyond original windows, 6 permanent pairs, 96 target starts; one additional bit suffices')
if __name__=='__main__':classify(Path(sys.argv[1]))
