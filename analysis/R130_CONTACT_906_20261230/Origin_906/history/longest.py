"""Rerun longest observed common suffix witnesses on both grids."""
from direct import tab,save,replay
out=[]
for n in [2048,1024]:
    for s in ['1','-1']:
        pairs=[r for r in tab(f'pairs{n}.csv') if r['sign']==s and int(r['first_R'])]
        ex=max(pairs,key=lambda r:int(r['first_R'])-int(r['meet']))
        out+=replay((n,ex))
save('longest.csv',out)
