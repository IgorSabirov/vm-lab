from earlier import *
def location(i,l):return i%l,i//l
def here(z,i,l):
    x,y=location(i,l)
    return sum(((v[y]>>x)&1)<<j for j,v in enumerate(z))
def alter(z,i,l,b):
    x,y=location(i,l)
    def sub(Y,j): return Y[:y]+((Y[y]&~(1<<x))|(((b>>j)&1)<<x),)+Y[y+1:]
    return tuple(sub(Y,j) for j,Y in enumerate(z))
def propagate(z,m,s,l,k):
    Q=[z]
    for j in range(k):
        w=v.step(z,s,l,m)
        assert v.step(w,-s,l,m)==z
        Q.append(w);z=w
    return Q
def init(grid,x,y,l):
    w=grid.replace('u',str(x)).replace('v',str(y))
    return v.toboard([(j%4,j//4,int(c))for j,c in enumerate(w)if int(c)],l)
def old(a,s):return a&1 if s==1 else a>>1
def current(a,s):return a>>1 if s==1 else a&1
def act(Q,r,l,s):return old(here(Q[-2],r,l),s)^current(here(Q[-1],r,l),s)
def mirror(c):return (c&1)*2+(c>>1)
def run():
    rows=[];actu=[];reps=[];tot=0
    for tag in ('rect','sq'):
        for l in (4,5,8):
            for h in csv.DictReader(open(D.parent/(tag+str(l))/'input_hits.csv')):
                tot+=1;w=h['grid']
                m,r,q,z,t,k=[int(h[j])for j in ['mode','r','q','M','t','delay']];T=t+k
                assert len({r,q,z})==3
                for s in [1,-1]:
                    grid=w if s>0 else w.translate(str.maketrans('12','21'))
                    med=[];acts=[];ends=[];alts=[];hold=[];allstates=[];delayed=[];again=[]
                    for u,p in product([1,2],repeat=2):
                        X=init(grid,u,p,l);assert here(X,r,l)==u and here(X,q,l)==p
                        Q=propagate(X,m,s,l,T+32)
                        M=here(Q[t],z,l);Y=here(Q[T],r,l);F=act(Q[:T+1],r,l,s)
                        med.append(M);acts.append(F);ends.append(Y);allstates.append(Q[T])
                        A=[];B=[]
                        for c in range(4):
                            W=propagate(alter(Q[t],z,l,c),m,s,l,k)
                            A.append(act(W,r,l,s));B.append(here(W[-1],r,l))
                        assert join(A)in ('0001','1110') and A[M]==F and B[M]==Y
                        alts.append(B)
                        keep=next((j for j in range(1,33) if here(Q[T+j],r,l)!=Y),33)
                        hold.append(keep)
                        extra=[propagate(alter(Q[T],r,l,c),m,s,l,32) for c in range(4)]
                        equals=[j for j in range(1,33) if all(here(zz[j],r,l)==Y for zz in extra)]
                        delayed.append(equals)
                        again.append(''.join(str(here(zz[T],r,l))for zz in extra))
                        rows.append([tot,s,u,p,join(here(a,r,l)for a in Q[:T+1]),join(here(a,z,l)for a in Q[:T+1]),M,F,Y,join(A),join(B),keep,again[-1],' '.join(map(str,equals))])
                    assert len(set(allstates))==4
                    assert join(acts) in ('0110','1001') and join(int(x==3)for x in med)in('0110','1001')
                    assert ends[:2]==ends[2:]
                    assert len(set([int(h['exact'])]+[int(all((c==Y)==((d==3)==(M==3))for M,Y,vec in zip(med,ends,alts)for d,c in enumerate(vec)))]))==1
                    assert join(med)==(h['med']if s==1 else join(mirror(int(c))for c in h['med'][::-1]))
                    assert join(ends)==(h['final']if s==1 else join(mirror(int(c))for c in h['final'][::-1]))
                    off=join(y^(a*(2 if s>0 else 1))for y,a in zip(ends,acts))
                    on=join(y^((1-a)*(2 if s>0 else 1))for y,a in zip(ends,acts))
                    assert off[:2]!=off[2:] and on[:2]!=on[2:]
                    cl=[''.join(map(str,k)) for k in zip(*alts)]
                    same=set.intersection(*(set(j)for j in delayed))
                    actu.append([tot,tag,l,m,s,grid,r,q,z,t,T,join(med),join(acts),join(ends),off,on,*cl,min(hold),int(all(g[:2]!=g[2:]for g in cl)),h['exact'],h['weight'],' '.join(map(str,sorted(same)))])
    write('closed','id series L mode sign grid r q M t T med action final disable force m0 m1 m2 m3 dwell all_clamps_break_independence exact weight repeat_all',actu)
    write('closed_detail','id sign u v R_path M_path med action result command_table result_table dwell second_T common_after_kick',rows)
    for r in actu:
        if r[4]==1:print(r)
if __name__=='__main__':run()
