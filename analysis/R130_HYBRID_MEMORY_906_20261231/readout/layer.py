"""Test whether two alternatives to one reference can collide on E and N."""
import json,sys,csv
from collections import defaultdict, Counter
from pathlib import Path
from law import *
ROOT=Path(sys.argv[1])
rows=defaultdict(list)
for r in read(ROOT/'allcol/actual_paths.csv'):
    if int(r['minimum'])>0:
        assert r['dir']=='-1'
        rows[decode(r['preI'])].append(r)
assert sum(map(len,rows.values()))==29126
out=Counter();examples=[];global_classes=defaultdict(set)
global_exemplar={};ge=None
def compare_shift(x,u,v):
    """Align the copies with a shift preserving the original reference, if possible."""
    for k in range(1,len(x)):
        if turn(x,k)!=x:continue
        p=u;q=turn(v,k)
        if traj(p)[2]==traj(q)[2]:return True
    return False

for x,rs in rows.items():
    orig=traj(x)
    groups=defaultdict(list)
    for r in rs:
        y=decode(r['other']); t=traj(y)
        assert occupancy(y)==occupancy(x)
        assert t[0]==orig[0] and t[1]!=orig[1] and t[2][0]!=orig[2][0]
        groups[t[1]].append((y,t[2],r))
        key=(t[0],len(y),t[1])
        seq=tuple(bytes(sorted(c%4 for c in b)) for b in t[2])
        global_classes[key].add(seq)
        if key in global_exemplar and ge is None:
            v,prev,pr=global_exemplar[key]
            if prev!=seq:
                k=next(j for j in range(72) if seq[j]!=prev[j])
                ge=(v,pr,y,r,k)
        else:global_exemplar[key]=y,seq,r
    out['reference_cuts']+=1
    out['inputs']+=len(rs)
    out['EN_classes']+=len(groups)
    for n,g in groups.items():
        if len(g)<2:continue
        out['ambiguous_EN']+=1
        out['pairs_with_equal_EN']+=len(g)*(len(g)-1)//2
        distinct=False
        for b,(v,B,rb) in enumerate(g):
            for u,A,ra in g[:b]:
                if same(u,v): 
                    out['rotation_pairs']+=1
                    continue
                if A==B:
                    out['nonsymmetric_same_I_72']+=1
                    continue
                distinct=True
                k=next(i for i in range(72) if A[i]!=B[i])
                out['nonsymmetric_diff_I_72']+=1
                if int(ra['minimum'])==int(rb['minimum'])==2:out['both_cost_2']+=1
                shift_free=sorted(c%4 for c in A[k])!=sorted(c%4 for c in B[k])
                if shift_free:out['type_counts_differ_at_first']+=1
                if any(sorted(c%4 for c in z)!=sorted(c%4 for c in t) for z,t in zip(A,B)):
                    out['type_counts_ever_differ']+=1
                if compare_shift(x,u,v):out['agreement_under_reference_stabilizer']+=1
                else:out['different_under_reference_stabilizer']+=1
                examples.append((not shift_free,max(int(ra['minimum']),int(rb['minimum'])),k,x,u,v,n,ra,rb))
        if distinct:out['EN_classes_with_distinct_I']+=1
out['global_EN_classes']=len(global_classes)
out['global_EN_with_unequal_type_counts']=sum(len(s)>1 for s in global_classes.values())
if ge:
    v,pr,y,r,k=ge
    Path('global_example.json').write_text(json.dumps(dict(u=pr,v=r,step=k,u_cmd=display(traj(v)[2][k]),v_cmd=display(traj(y)[2][k])),indent=2,sort_keys=True)+'\n')
print(json.dumps(dict(out),indent=2,sort_keys=True))
if examples:
    rank,cost,k,x,u,v,n,ra,rb=min(examples,key=lambda q:q[:6])
    detail=dict(reference=encode(x),orbit=ra['orbit'],phase=ra['phase'],k=k,
                u=ra,v=rb,E=list(traj(x)[0]),N=list(n))
    au,av=traj(u),traj(v)
    detail.update(u_cmd=display(au[2][k]),v_cmd=display(av[2][k]))
    Path('layer_example.json').write_text(json.dumps(detail,indent=2,sort_keys=True)+'\n')
