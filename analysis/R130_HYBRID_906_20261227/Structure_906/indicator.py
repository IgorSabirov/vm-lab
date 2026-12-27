"""What can one read from one indicator per tracked carrier?
Only single-carrier transition support is known. Neither geometry nor dates of encounters are given.
"""
from collections import Counter,defaultdict
import csv,json
from pathlib import Path
def main():
    t=json.loads(Path('all.json').read_text())['transitions']
    allowed={(a,u) for d,x,y,a,b,u,v,n in t if d==1}
    assert allowed=={(b,v)for d,x,y,a,b,u,v,n in t if d==1}
    assert allowed=={(u,a)for d,x,y,a,b,u,v,n in t if d==-1}
    state={}
    for row in csv.DictReader(open('46.csv')):
        for k,col in [('t','colors'),('end','colors_end')]:
            c=tuple(map(int,row[col]))
            assert state.setdefault(int(row[k]),c)==c
    def count(i,start,end,z):
        # Dynamic programming on colour paths, transition multiplicity ignored.
        f={a:int((a==z)==(state[start][i]==z))for a in (1,2,3)}
        for j in range(start+1,end+1):
            f={b:sum(f[a]for a,v in allowed if b==v) if (b==z)==(state[j][i]==z) else 0 for b in f}
        return sum(f.values())
    data={}
    for mode in ('forward','past','symmetric'):
        data[mode]={}
        for z in (1,2,3):
            row=[]
            for r in range(20):
                a=0 if mode=='forward' else -r
                b=0 if mode=='past' else r
                row.append([count(i,a,b,z)for i in range(3)])
            data[mode][z]=dict(full_counts=row[-1],first_unambiguous=next((i for i,v in enumerate(row) if v==[1,1,1]),None))
    return data
if __name__=='__main__':print(json.dumps(main(),indent=2))
