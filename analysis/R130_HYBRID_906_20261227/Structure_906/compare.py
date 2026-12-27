"""Compare all six bijections at coarse and refined resolutions."""
from itertools import combinations, permutations, product
from pathlib import Path
from witness import alternatives,test,initial,remove,r
from trajectories import incidence
import json
def read(name):
    return json.loads(Path(name+'.json').read_text())
def main():
    mem=read('memory/colors')
    testwords=read('witness')['stats']
    signatures=read('discovery')['sensitivity']
    aliases=set(alternatives())
    base=tuple(map(r.local,range(16)))
    letters={};counts={}
    for flags in product((0,1),repeat=3):
        option=tuple(i for i,x in enumerate(flags) if x)
        letters[option]=mem[''.join(str(i+1)for i in option)or 'empty']['count']
        z,l,p=initial((4,6))
        for i,keep in enumerate(flags):
            if not keep:z=remove(z,l,i)
        w=r.word(z)
        obs=list(test(w,base,19))
        counts[option]=sum(list(test(w,t,19))==obs for t in aliases)-1
    assert sorted(counts.values())==[0]+[719]*7
    edges=testwords['edges']
    inc=incidence(edges)
    norm_letters=[letters[tuple(i for i in range(3)if i!=k)]/334 for k in range(3)]
    norm_counts=[counts[tuple(i for i in range(3)if i!=k)]/719 for k in range(3)]
    cmp=[]
    trace=read('witness')['stats']
    for perm in permutations(range(3)): # takes carrier -> colour (0-based)
        coarse=all((letters[tuple(sorted(perm[i]for i in s))]==0)==(counts[s]==0) for s in counts)
        matches=any(all(list(int(i in pair)for pair in order)==signatures[perm[i]]for i in range(3))for order in permutations(edges))
        assert matches==((tuple(i+1 for i in perm)) in inc)
        # Compare the tested active relation on colours with sharing a partner.
        A=[[i!=j and any(i in ab and j in ab for ab in edges)for j in range(3)]for i in range(3)]
        B=[[i!=j and any(A[i][k] and A[k][j]for k in range(3))for j in range(3)]for i in range(3)]
        D=read('discovery')
        h,p=D['weight_preserving'][0]
        R=[[abs(h[3*perm[i]+p[perm[j]]])for j in range(3)]for i in range(3)]
        assert (B==R)==matches
        assert A!=R
        cmp.append(dict(carrier_to_color=[i+1 for i in perm],all_required=coarse,
            contact_support=matches,raw_meetings_equal_active=A==R,
            common_partner_equal_active=B==R,
            preserves_deletion_fractions=all(norm_letters[perm[i]]==norm_counts[i]for i in range(3))))
    return dict(palette_collisions={str(k):v for k,v in letters.items()},
            competing_tables={str(k):v for k,v in counts.items()},bijections=cmp)
if __name__=='__main__':print(json.dumps(main(),indent=1))
