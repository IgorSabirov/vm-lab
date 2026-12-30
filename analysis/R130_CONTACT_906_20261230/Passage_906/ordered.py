"""Post-hoc test of the example picked from the prior trajectories."""
from probe import one,write,table
if __name__=='__main__':
    rows=[]
    for n in [2048,1024,4096]:
        left=[r for r in table('gates.csv')if (int(r['rate']),r['seed'],r['sign'],r['start'])==(n,'90816','-1','593A0')]
        right=one((n,90822,-1,0,'593A0',True))
        for p,q in zip(left,right,strict=True):
            assert int(p['W'])==q['W']
            if q['W']:assert str(p['B'])==str(q['B'])
            if q['k']<=12:assert p['ring']==q['ring'] and int(p['R'])==q['R']
            if q['k']==13:assert int(p['R'])!=q['R'] and int(p['length'])!=q['length']
        rows+=right
    write('ordered.csv',rows)
