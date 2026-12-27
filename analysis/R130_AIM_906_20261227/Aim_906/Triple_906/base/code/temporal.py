"""All permutations, all offsets in {-1,0,1}, all Boolean tables at one address."""
from observations import *
def run():
    table=defaultdict(Counter)
    for (m,L,d),film in films():
        for t in range(-2*L,2*L+1):
            now=film[t][1]
            for n in (1,2,3):
                left=film[t-1][1][n];center=now[n];right=film[t+1][1][n]
                others=sorted(set(now)-{n})
                covered=left|center|right|now[others[0]]|now[others[1]]
                table[m,n][0,0]+=L*L-len(covered)
                for x in covered:
                    code=4*(x in left)+2*(x in center)+(x in right)
                    goal=(x in now[others[0]])+2*(x in now[others[1]])
                    table[m,n][code,goal]+=1
    details=[];tests=[]
    for (m,n),stat in sorted(table.items()):
        for (c,y),num in sorted(stat.items()):details.append((m,n,format(c,'03b'),y,num))
        for bit in [0,1]:
            for mask in range(8):
                v=sorted({c&mask for c in range(8)})
                best=10**100;cnt=0;codes=[]
                for pattern in range(1<<len(v)):
                    tt={h:pattern>>i&1 for i,h in enumerate(v)}
                    bad=sum(num for (c,y),num in stat.items()if tt[c&mask]!=((y>>bit)&1))
                    if bad<best:best=bad;cnt=0;codes=[]
                    if bad==best:
                        cnt+=1;codes.append(''.join(str(tt[k&mask])for k in range(8)))
                tests.append([m,n,bit,format(mask,'03b'),best,cnt,codes[0]])
                if not best:print(tests[-1])
    save('truth','mode neutral triple output count',details)
    save('synthesis','mode neutral target_index used_inputs min_errors minimizers first_table',tests)
if __name__=='__main__':run()
