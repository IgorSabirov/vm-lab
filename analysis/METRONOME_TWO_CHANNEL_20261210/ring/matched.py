"""One common delay at both requested radii, matched impulse and duration."""
from experiment import prepare,write,mapped,MASK
from threshold import classify
def main():
    jobs=[]
    for r in (.07,.085):
        for dt in (.002,.001,.0005):
            prep=prepare(r,dt)
            for k in MASK:
                for w in ([10] if k=='free' else [0,10]):
                    jobs.append((r,dt,prep,.3316,k,w))
    def sample(z):
        r,dt,pr,d,k,w=z
        return dict(radius_mm=round(r*1e3),dt=dt,delay_P=d,control=k,window_P=w,mode=classify(*z))
    write('matched',mapped(sample,jobs))
if __name__=='__main__':main()
