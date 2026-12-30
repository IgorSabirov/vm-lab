"""Two readings on exactly the existing E02 impulse, no reselection. Test all b by covariance."""
from confirm import *
def check():
    out=[];count=Counter();labels=defaultdict(list);cut={q['word']:q['last_cut']for q in csv.DictReader(open('out/cuts.csv'))}
    for q in csv.DictReader(open('out/rays.csv')):
        w=q['word'];s=-1
        T=int(q['duration']);V=int(q['slope']);A=int(q['anchor'])
        r=induct.find(w,s,1000);B,C=body(r)
        assert (A,T,V)==(r['anchor'],r['duration0'],r['duration_slope'])
        # tick() proves fixed order, gates, and equality/simultaneity of phases.
        for seq in [B,C]:
            for x,y in zip(seq,seq[1:]):assert x[0]<y[0]and x[1]<=y[1]or x[:2]==y[:2]
        arr=[]
        for b in range(3):
            (p,h,_,_,x,y),=[e for e in B if e[2:4]==(0,2-b)]
            dl=sum(1 if m in ['3','C']else -1 for a,u,i,j,m in C if a==p and u==h)
            yy=int(any(i==2 and a==p and u==h and v>=2 and w0%2 for a,u,i,j,v,w0 in B))
            arr.append((dl,yy,x))
        assert len({x for d,y,x in arr})==3
        # Exact raw D in forward physical chronology = -delta on the reverse ray.
        dy=[(-d,y)for d,y,x in arr]; code=[clock.code(x)for d,y,x in arr]
        inject=len(set(dy))==3;equal=code==dy;canonical=all(x==1+b for b,(d,y,x)in enumerate(arr))
        aligned=equal and canonical
        stable=all((int(d==-1),y)==clock.code(x)for d,y,x in arr)
        k=int(q['kappa']);count[k,inject,equal,canonical]+=1
        if aligned: labels[cut[w]].append(w)
        out.append([w,cut[w],k,q['merge12'],int(inject),int(equal),int(canonical),int(aligned),int(stable),*[v for d,y,x in arr for v in (-d,y,x)]])
        if w=='130320':
            assert arr==[(-1,0,1),(0,0,2),(0,1,3)]
            # In consecutive blocks k>=0, the marked offsets are -1,0,+1.
            assert sorted((a,h,j)for a,h,i,j,x,y in B if i==0)==[(49,0,1),(50,0,2),(51,0,0)]
            assert sorted((a,h,m)for a,h,i,j,m in C)==[(47,0,'3'),(48,0,'C'),(50,0,'12'),(52,0,'C')]
            assert {a for a,h,i,j,x,y in B if i==2 and x>=2 and y%2}=={51}
            # First earlier complete triplet, and failures in transition.
            t=list(csv.DictReader(open('out/renaming.csv')))
            for u in (42,43,44):
                f=t[u];b=(43-u)%3
                assert int(f['step'])==u and f['sign']=='-1'and f['E02_b'+str(b)]=='1'
                assert (int(f['delta_along_ray']),int(f['Y2']),int(f['a_if_E_b'+str(b)]))==arr[b]
    write('coincidence','word orbit kappa merger DY_injective DY_code_a a_equals_1plusb both binary D0 Y0 a0 D1 Y1 a1 D2 Y2 a2',out)
    print('kappa,injective,exact,canonical:',count)
    print('aligned',dict(labels))
    print('stats',[(k,sum(x[2]==k for x in out),[sum(x[j]for x in out if x[2]==k)for j in range(4,9)])for k in(2,6)])
if __name__=='__main__':check()
