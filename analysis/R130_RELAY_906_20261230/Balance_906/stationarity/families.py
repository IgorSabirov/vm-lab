from solo import *
def a(g):
    return read('3'+'0'*(g-1)+'D'+'0'*(g-2)+'E'+'0'*(g-1))
def b(g):
    return read('09'+'0'*(g-1)+'F'+'0'*(g-1)+'6'+'0'*(g-1))
def c(g):
    return read('0B'+'0'*(g-1)+'7'+'0'*(g-1)+'84'+'0'*(g-2))
def rotate(x,y):
    return len(x)==len(y)and show(y)in show(x)*2
def test(g,s):
    start=a(g);w=start
    events=[[(1,1),(2,3),(3,2)],[(1,2),(2,1),(3,3)],[(1,3),(2,2),(3,1)]]
    sizes={0:1,g-1:1,2*g:-1,2*g+1:-1}
    for j in range(3*g):
        t=(s*j)%(3*g);d=G(w,s)
        assert not j or not rotate(w,start)
        # On a reverse ray the orientation of the pre-I cut is changed.
        h=pulse(w,1)if s>0 else pulse(Q(L(w,-1),-1),-1)
        e=t if s>0 else (t-1)%(3*g)
        assert h==(events[e//g] if e%g==0 else [])
        assert len(d)-len(w)==s*sizes.get(e,0)
        assert poids(w)=='2222'
        if t%g==0:assert rotate(w,(start,b(g),c(g))[t//g])
        w=d
    assert rotate(w,start)
if __name__=='__main__':
    assert __debug__
    with open(Path(sys.argv[1])/'scaled.csv','w') as f:
        tab=csv.writer(f,lineterminator='\n')
        tab.writerow(['gap','input','phase1','phase2','period','length_min','length_max'])
        for g in range(3,66,2):
            for s in [1,-1]:test(g,s)
            tab.writerow([g,show(a(g)),show(b(g)),show(c(g)),3*g,3*g-1,3*g+1])
    print('32 odd spacings, full periods on both signs')
