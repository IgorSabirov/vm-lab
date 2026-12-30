#!/usr/bin/env python3
"""Exact orbit counts and independent checks against the supplied G and G^-1."""
from pathlib import Path
from collections import defaultdict,Counter
import sys,csv,gzip,shutil,tempfile,math,subprocess
HERE=Path(__file__).resolve().parent
sys.dont_write_bytecode=True
sys.path.insert(0,str(HERE.parent/'source'))
import dense as D
import Hybrid_906 as H
D.law='G'
def save(name,header,rows):
    with (HERE/name).open('w',newline='')as f:
        w=csv.writer(f,lineterminator='\n');w.writerow(header.split());w.writerows(rows)
def local(z):
    v=[((m&1)+2*bool(m&4),((m>>1)&1)+2*bool(m&8)) for m,a,b in z]
    ret=0
    for i in range(len(z)):
        x,y,p,q=(v+v)[i:i+4]
        if not all(x):continue
        if y[0] and y[0]==y[1]:r=y[0];u=p
        elif not y[0] and y[1] and (y[1],0)==p:r=y[1];u=q
        else:continue
        if x[::-1]==u and len(set(x+(r,)))==2:ret+=1
    return ret
def colours(z):
    a={i:(m&1)+2*bool(m&4) for m,i,j in z if i is not None and i%3==1}
    b={j:((m>>1)&1)+2*bool(m&8) for m,i,j in z if j is not None and j%3==1}
    return ''.join(str(q[i]) for q in (a,b) for i in sorted(q))
def phase(x,t):return ''.join(str(1+(int(c)-1+t)%3)for c in x)
def verify(w,s,expected):
    d=len(w);z=D.parse(''.join('09'+c+'6'for c in w))
    y=H.named(tuple(m for m,i,j in z))
    v=colours(z)
    conflict=int(bool(set(v[:d])&set(v[d:])&{'1','2'}))
    hit=miss=leave=0;ini=late=''
    for t in range(1,47):
        z=D.step(z,s)[1];y=(H.step if s==1 else H.undo)(y)
        if t==1:h=local(z);frame=''.join('%X'%m for m,i,j in z)
        if t==(4 if s==1 else 3):ex=len(z)-4*d
        if not leave and t<=3*d and len(z)!=d*(3 if t*s%3==2 else 4):leave=t*s
        if t==23:mid=colours(z);hit=int(mid==phase(v,t*s))
        if 24<=t and leave and hit and not miss and colours(z)!=phase(v,t*s):
            miss=t*s;ini=phase(v,t*s);late=colours(z)
        if t in (1,23,46) or t*s==miss or t*s==leave:
            assert H.cyclic(tuple(m for m,i,j in z))==H.cyclic(H.word(y))
    end=colours(z);last=int(end==phase(v,46*s));sec=int(end==phase(mid,23*s))
    actual=(conflict,h,ex,leave,hit,last,sec,miss)
    assert expected==actual,(w,s,expected,actual)
    return [w,s,frame,v,mid,end,*actual,ini,late]
def tabulate(path):
    joint={};misses={};check={};errors=Counter();total=defaultdict(Counter)
    def add(index,key,w,p):
        rec=index.setdefault(key,[0,0,w]);rec[0]+=p;rec[1]+=1
        return rec[1]==1
    with open(path) as stream:
        next(stream)
        for line in stream:
            w,rest=line.split(',',1); d=len(w)
            p,s,r,h,x,t,a,b,c,m=map(int,rest.split(','))
            e=int(t!=0);both=a*c
            assert s in (-1,1) and d%p==0 and p>0
            assert e==r and h==x and (not e)==bool(both)
            assert not m or (e and a and 24<=m*s<=46)
            assert not (e and a) or m
            assert both==a*b==b*c
            key=(d,s,r,h,x,e,a,b,c,both)
            witness=add(joint,key,w,p)
            if e and a:witness=add(misses,(d,s,h,m),w,p) or witness
            if witness or d<=3:check[w,s]=(r,h,x,t,a,b,c,m)
            u=total[d,s];u['classes']+=1;u['words']+=p;u['conflict']+=p*r;u['warning']+=p*(h>0)
            u['exit']+=p*e;u['phase23']+=p*a;u['phase46']+=p*b;u['both']+=p*both
            u['exit_phase23']+=p*e*a;u['exit_phase46']+=p*e*b;u['exit_second23']+=p*e*c
            u['phase46_fail_H0']+=p*(1-b)*(h==0);u['phase46_pass_Hpos']+=p*b*(h>0)
    for (d,s),u in total.items():
        assert u['words']==7**d
        assert u['classes']==sum(7**math.gcd(d,k) for k in range(d))//d
        assert u['both']==2*4**d+2*3**d-4*2**d+1
    assert len(total)==14
    h1='d sign R_conflict H excess exit phase23 phase46 second23 both words classes example'
    save('joint.csv',h1,[list(k)+v for k,v in sorted(joint.items())])
    save('misses.csv','d sign H first_miss words classes example',[list(k)+v for k,v in sorted(misses.items(),key=lambda q:(q[0][:3],abs(q[0][3])))])
    cols='classes words conflict warning exit phase23 phase46 both exit_phase23 exit_phase46 exit_second23 phase46_fail_H0 phase46_pass_Hpos'
    save('totals.csv','d sign '+cols,[list(k)+[u[i]for i in cols.split()]for k,u in sorted(total.items())])
    save('checks.csv','z sign frame1 initial at23 at46 R_conflict H excess exit_time phase23 phase46 second23 first_miss expected_at_miss actual_at_miss',
         [verify(w,s,v)for (w,s),v in sorted(check.items())])
    with open(path,'rb')as raw,open(HERE/'orbits.csv.gz','wb')as fp:
        with gzip.GzipFile(fileobj=fp,mode='wb',compresslevel=4,filename='',mtime=0)as out:
            shutil.copyfileobj(raw,out)
    print('checks',len(check),'orbits',sum(t['classes'] for t in total.values()),'directed starts',sum(t['words']for t in total.values()))
def main():
    if not __debug__:raise ValueError('Assertions must be enabled.')
    with tempfile.TemporaryDirectory() as tmp:
        exe=Path(tmp)/'scan';out=Path(tmp)/'raw.csv'
        subprocess.run(['g++','-O3','-std=c++17',str(HERE/'scan.cpp'),'-o',str(exe)],check=True)
        with out.open('wb')as fp:subprocess.run([str(exe)],stdout=fp,check=True)
        tabulate(out)
if __name__=='__main__':main()
