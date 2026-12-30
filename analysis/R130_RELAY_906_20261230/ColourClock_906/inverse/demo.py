"""Read only the uncoloured, tagged E log and a known occupancy."""
from inverse import solve,pack

def log(text):
    rows=text.split('/')
    data=tuple((t,int(x[0]),3+int(x[1]))for t,row in enumerate(rows)for x in row.split())
    return len(rows),data

for a,b in [('00 11/22/02 10 21//01 12 20', '01 12 20/02 10 21/00 11//22'),
            ('00 11/10 22/02 21/01 12 20/00 11','01 12 20/02 21/10 22/00 11/01 12 20')]:
    geom='333'
    d,_,k=solve(geom,{1:log(a),-1:log(b)},limit=0)
    assert k==0 and all(c in (1,2,4)for c in d)
    print(pack(geom,[v.bit_length()for v in d]))
