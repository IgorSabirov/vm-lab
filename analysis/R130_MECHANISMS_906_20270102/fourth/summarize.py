"""Integer recurrence for all fourth-step branch counts, independent of combine.py."""
import csv
from fractions import Fraction
import sys


def rows(name):
    with open(name, encoding='ascii') as f:
        return [line.split() for line in f if line.strip()]


def event_counts(tag):
    # At size n, a freely admitted word with d<=n has 256**(n-d) continuations.
    # A finite closure correction at n cannot be extended by this recurrence.
    records = rows('full'+tag+'.log')
    assert [int(r[0]) for r in records] == list(range(2,32))
    free = [0]*4
    result = {}
    for r in records:
        n, work, *v = map(int,r)
        assert len(v)==8 and 0 <= work < 3*10**11
        if n>18:
            assert work==0 and not any(v)
        free = [256*x+y for x,y in zip(free,v[:4])]
        actual = tuple(x+y for x,y in zip(free,v[4:]))
        assert min(actual)>=0
        result[n] = actual
    # Compare every event separately with the infinite-word calculation.
    margin, = rows('margin'+tag+'.log')
    assert margin[:2] == [tag[0],tag[1:]]
    target = tuple(map(Fraction,margin[2:]))
    for n in range(14,32):
        assert tuple(Fraction(t,256**n) for t in result[n])==target
    return result


def net(e):
    return e[0]+e[1]-e[2]-e[3]


def main():
    tags = ('S1','S-1','G1','G-1')
    data = {t:event_counts(t) for t in tags}
    direct = rows('direct.log')
    assert [(int(r[0]),int(r[1])) for r in direct] == [(n,t) for n in [2,3] for t in range(4)]
    for row in direct:
        n,r,_,_,_,d4 = map(int,row)
        assert n*net(data[tags[r]][n])==d4
    four = rows('direct4.log')
    assert four[0]==['n=4','weighted','starts',str(256**4),'representatives',str((256**4+256**2+2*256)//4)]
    assert [r[0] for r in four[1:]]==['S+','S-','G+','G-']
    for tag,row in zip(tags,four[1:]):
        assert row[-2]=='d4' and int(row[-1])==4*net(data[tag][4])
    for tag,threshold in zip(tags,(14,14,14,12)):
        seq=data[tag]
        assert max(n for n in range(3,32) if net(seq[n])!=256*net(seq[n-1]))==threshold
    out=csv.writer(sys.stdout,lineterminator='\n')
    out.writerow(['n','law','denominator','plus_3','plus_C','plus_12','plus_84',
                  'minus_3','minus_C','minus_12','minus_84',
                  'mean_plus_numerator','mean_minus_numerator',
                  'delta4_numerator','delta4_exact','correction_times_2pow108'])
    for n in range(2,32):
        for law in 'SG':
            plus=data[law+'1'][n]
            minus=data[law+'-1'][n]
            if law=='S':
                assert plus==tuple(minus[i] for i in [1,0,3,2])
            gap=net(minus)-net(plus)
            assert gap>0 if law=='G' else gap==0
            den=256**n
            delta=Fraction(gap,den)
            limit=Fraction(net(data[law+'-1'][31])-net(data[law+'1'][31]),256**31)
            correction=(delta-limit)*2**108
            assert correction.denominator==1
            if law=='G' and n>=14:
                assert delta.denominator==2**108
            out.writerow([n,law,den,*plus,*minus,net(plus),net(minus),gap,delta,correction])


if __name__ == '__main__':
    main()
