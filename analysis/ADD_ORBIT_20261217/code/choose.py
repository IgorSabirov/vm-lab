"""Input contains only anonymous counts of completed intervals. No role, model or incoming sign."""
import sys,csv
def choose(lw,ln,rw,rn,up,down):
    if not ln or not rn: score='empty'
    else:
        a=rw*ln-lw*rn
        score='right' if a>0 else 'left' if a<0 else 'tie'
    shift='conflict' if up and down else 'right' if up else 'left' if down else 'none'
    return score,shift
if __name__=='__main__':
    with open(sys.argv[1]) as fr,open(sys.argv[2],'w',newline='') as fw:
        inp=csv.reader(fr);next(inp)
        out=csv.writer(fw);out.writerow(['code','tail','switch'])
        neg={'left':'right','right':'left'}
        for r in inp:
            a,b,c,d,e,f=map(int,r[1:7]);j=choose(a,b,c,d,e,f)
            assert choose(c,d,a,b,f,e)==tuple(neg.get(x,x) for x in j)
            out.writerow([r[0],*j])
