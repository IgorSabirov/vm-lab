"""Cross-check symbolically generated changes against the dense C++ trajectory."""
from certificate import forward, backward, require
from steps import parse
from contextlib import redirect_stdout
import io

def check(summary,path):
    idx,t0,base,duration,changes=summary
    data=parse(path)
    require((t0,base.c)==data[idx],'initial state')
    i=idx+1
    t=t0
    j=0
    while i<len(data):
        for dt,u in changes:
            if i==len(data):break
            predicted=t+dt.c+j*dt.b,u.c+j*u.b
            require(data[i]==predicted,('event mismatch',i,data[i],predicted))
            i+=1
        t+=duration.c+duration.b*j
        j+=1
    print(path,'event indices',idx,'through',i-1,'matched')
if __name__=='__main__':
    with redirect_stdout(io.StringIO()):
        f=forward()
        b=backward()
    check(f,'run_forward.csv')
    check(b,'run_reverse.csv')
