"""Audit of the two time directions for the 10 words where exact=0.
Only Python's standard library. Port tags below never enter a transition test.
"""
from collections import Counter
from pathlib import Path
import csv

WORDS = (
    '000000005550A0000AA0555A', '00000000A5550AA0000A0555',
    '000000055500A0000AA5550A', '0000000A0555AA0000A00555',
    '000000A0000A005550A0555A', '000000A0000A055500A5550A',
    '000000A0555A005550A0000A', '000000A5550A055500A0000A',
    '00005000AA0050000550AA55', '0000500AA0005000055AA055',
)
ROOT = Path(__file__).resolve().parents[1] / 'data'
ZERO = ('', 0)
FREE = (0, 2, 1, 3)
MEET = {1: (0, 2, 3, 1), -1: (0, 3, 1, 2)}

def start(w):
    tags = Counter()
    def new(label):
        tags[label] += 1
        return (label + str(tags[label]), 3)
    assert set(w) == set('05A')
    return tuple((new('A') if x=='5' else ZERO, new('B') if x=='A' else ZERO) for x in w)

def word(z):
    return ''.join('0123456789ABCDEF'[(0,1,4,5)[a[1]] + (0,2,8,10)[b[1]]] for a,b in z)

def canonical(z):
    return min(z[i:]+z[:i] for i in range(len(z)))

def Q(z, sign):
    return tuple((z[(i+sign)%len(z)][0], cell[1]) for i,cell in enumerate(z))

def L(z, sign):
    def change(cell):
        m = MEET[sign] if cell[0][1] and cell[1][1] else FREE
        return tuple((tag,m[col]) for tag,col in cell)
    return tuple(map(change,z))

def I(z):
    """Simultaneous involution. Identical treatment of the cyclic seam."""
    out = []
    operations = []
    n = len(z)
    for i,(a,b) in enumerate(z):
        c,d = z[(i+1)%n]
        e,f = z[i-1]
        if a[1] == b[1] == 1:
            out.extend(((a,ZERO),(ZERO,b)))
            operations.append(('S1',a[0],b[0]))
        elif a[1] == b[1] == 2:
            out.extend(((ZERO,b),(a,ZERO)))
            operations.append(('S2',a[0],b[0]))
        elif (a[1],b[1],c[1],d[1]) == (1,0,0,1):
            out.append((a,d))
            operations.append(('J1',a[0],d[0]))
        elif (a[1],b[1],c[1],d[1]) == (0,2,2,0):
            out.append((c,b))
            operations.append(('J2',c[0],b[0]))
        elif (e[1],f[1],a[1],b[1]) not in ((1,0,0,1),(0,2,2,0)):
            out.append((a,b))
    return tuple(out), frozenset(operations)

def step(z,s):
    return L(Q(I(z)[0],s),s) if s==1 else I(Q(L(z,s),s))[0]

def period(w,s):
    z = start(w)
    rows = []
    while True:
        y = step(z,s)
        assert canonical(step(y,-s)) == canonical(z)
        rows.append(z)
        if canonical(word(y)) == canonical(w):
            return rows
        z = y

def locate(z,tag):
    for cell in z:
        for k in (0,1):
            if cell[k][0] == tag:
                return cell[k][1],cell[1-k][0]
    raise AssertionError

def recolour(z,tag,alt):
    return tuple(tuple((p,alt if p==tag else c) for p,c in cell) for cell in z)

def names(x):
    return ' '.join('/'.join(op) for op in sorted(x))

def before_I(after_L,s):
    return after_L if s>0 else Q(after_L,-1)

def after_I(before_L,s):
    return Q(before_L,1) if s>0 else before_L

def probe(z,s,tag,other):
    """Replace only the just-written colour of tag by its free-flight result.
    Follow both continuations until the first change, checking all I decisions.
    d counts intervening identical applications of I, starting at zero.
    """
    c,partner = locate(z,tag)
    assert c != other and partner
    x,y = before_I(z,s),before_I(recolour(z,tag,other),s)
    d = 0
    seen = {}
    meetings = []
    while True:
        cx = locate(x,tag)[0]
        cy = locate(y,tag)[0]
        assert cx != cy and y == recolour(x,tag,cy)
        # A common rotation of the tagged pair leaves all future decisions
        # unchanged. Given x, the sole alternative colour cy fixes y exactly.
        key = (canonical(x),cy)
        if key in seen:
            return dict(d=None,loop_start=seen[key],loop_length=d-seen[key])
        seen[key] = d
        u,a = I(x)
        v,b = I(y)
        if a != b:
            assert abs(len(u)-len(v))==1 and len(a^b)==1
            (op,) = a^b
            assert tag in op[1:]
            reader = op[2] if op[1]==tag else op[1]
            return dict(d=d,within=' '.join(meetings),n_meet=len(meetings),
                        read_partner=reader,new_partner=int(reader!=partner),
                        actual_colour=cx,control_colour=cy,actual=names(a),control=names(b),
                        operation=op[0],executed=int(bool(a-b)),
                        before_I=word(x),control_I=word(y),N=len(u),control_N=len(v))
        assert v==recolour(u,tag,cy)
        x0 = after_I(u,s)
        y0 = after_I(v,s)
        p = locate(x0,tag)[1]
        if p:
            meetings.append(p)
        x,y = before_I(L(x0,s),s),before_I(L(y0,s),s)
        d += 1

def audits(w,s,path):
    for k,z in enumerate(path):
        # + step I_k Q L_k, - step L_k^-1 Q^-1 I_k.
        # k is always the non-negative index along this experiment.
        pre = Q(I(z)[0],1) if s==1 else z
        post = L(pre,s)
        for a,b in pre:
            if not (a[1] and b[1]):
                continue
            for (tag,c),p in ((a,b),(b,a)):
                val = MEET[s][c]
                free = FREE[c]
                row = dict(start=w,sign=s,k=k,writer=tag,partner=p[0],
                           before=c,after=val,free=free,changed=int(val!=free))
                if val != free:
                    row.update(probe(post,s,tag,free))
                    if row['d'] is not None:
                        row['read_k'] = k + (s==1) + row['d']
                yield row

def outputs(w,s,path,events):
    """Post-process the actual trajectory. Endpoint age starts on departure
    from colour 3, ends on return to 3. Each actual operation is logged once.
    Both endpoints are tested separately using the probes above.
    """
    live = {}
    table = [[] for _ in path]
    for r in events:
        table[r['k']].append(r)
    def refresh(k):
        for wr in table[k]:
            tag = wr['writer']
            if wr['before']==3:
                assert tag not in live
                live[tag] = [wr,0,[]]
            elif wr['after']==3:
                assert tag in live
                del live[tag]
            else:
                assert wr['free']==wr['after']
                live[tag][2].append(wr['partner'])
    for k,z in enumerate(path):
        if s<0:
            refresh(k)
        x = z if s>0 else Q(L(z,s),s)
        result,ops = I(x)
        for cell in x:
            for tag,c in cell:
                if not tag:
                    continue
                if tag not in live:
                    assert c==3
                else:
                    age = k - live[tag][0]['k'] - (s>0)
                    assert age>=0 and c==1+((age+(s<0))%2)
        for op,a,b in sorted(ops):
            row = dict(start=w,sign=s,k=k,operation=op,A=a,B=b,before_I=word(x),
                       after_I=word(result),operations_here=names(ops))
            for side,tag,partner in (('A',a,b),('B',b,a)):
                wr,n,through = live[tag]
                age = k - wr['k'] - (s>0)
                # Independently test removal immediately before the actual I.
                u,mut=I(recolour(x,tag,3))
                assert ops-mut=={(op,a,b)} and not mut-ops and abs(len(u)-len(result))==1
                # Verify that the first ever acted-upon use of both records
                # is also when the write-time probe first alters anything.
                if n==0:
                    assert wr['read_k']==k and wr['d']==age and wr['executed']
                    assert wr['read_partner']==partner and wr['operation']==op
                    assert wr['within']==' '.join(through)
                else:
                    assert wr['read_k']<k
                live[tag][1]+=1
                row.update({side+'_write':wr['k'],side+'_from':wr['partner'],
                            side+'_d':age,side+'_via':' '.join(through),side+'_use':n+1,
                            side+'_control_colour_now':3,side+'_control_N_now':len(u)})
            assert row['A_use']==row['B_use']
            row['first'] = int(row['A_use']==1)
            row['delayed'] = int(max(row['A_d'],row['B_d'])>0)
            row['both_delayed'] = int(min(row['A_d'],row['B_d'])>0)
            row['new_pair'] = int(row['A_from']!=b and row['B_from']!=a)
            row['free_delayed'] = int(any(row[h+'_d']>0 and not row[h+'_via']
                                          and row[h+'_from']!=partner for h,partner in [('A',b),('B',a)]))
            yield row
        if s>0:
            refresh(k)
    assert not live

def save(name,rows):
    fields = dict.fromkeys(k for row in rows for k in row)
    with (ROOT/(name+'.csv')).open('w',newline='',encoding='utf-8') as f:
        w = csv.DictWriter(f,fieldnames=fields,lineterminator='\n')
        w.writeheader()
        w.writerows(rows)

def main():
    assert __debug__
    all_events,all_outputs,summary = [],[],[]
    for w in WORDS:
        paths = {s:period(w,s) for s in [1,-1]}
        p=len(paths[1])
        assert len(paths[-1])==p
        assert all(canonical(word(z)) == canonical(word(paths[-1][-k])) for k,z in enumerate(paths[1]))
        for s,path in paths.items():
            # Match the earlier CSV's orbit key, including double occupancy F.
            key = min(canonical(word(z)) for z in path
                      if len(z)==24 and all(c in (0,3) for cell in z for _,c in cell))
            events = list(audits(w,s,path))
            all_events.extend(events)
            dif = [r for r in events if r['changed']]
            use = [r for r in dif if r['d'] is not None]
            real = [r for r in use if r['executed']]
            clean = [r for r in real if r['new_partner'] and not r['n_meet'] and r['d']]
            actions = list(outputs(w,s,path,events))
            all_outputs.extend(actions)
            first = [r for r in actions if r['first']]
            max_age = max(max(r['A_d'],r['B_d']) for r in first)
            n_delay = sum(r['delayed'] for r in first)
            print(w,s,'actions',len(actions),'first',len(first),'delayed',n_delay,'max age',max_age)
            summary.append(dict(start=w,orbit=key,sign=s,P=p,meetings=len(events)//2,
                departures=sum(r['before']==3 for r in events),used_before_return=2*len(first),
                actions=len(actions),first=len(first),repeat=len(actions)-len(first),
                first_delayed=n_delay,first_both_delayed=sum(r['both_delayed'] for r in first),
                first_delayed_new=sum(r['delayed'] and r['new_pair'] for r in first),
                first_free_delayed=sum(r['free_delayed'] for r in first),max_age=max_age,
                changed=len(dif),effects=len(use),executed=len(real),latent=len(use)-len(real),
                silent=len(dif)-len(use),executed_delayed=sum(r['d']>0 for r in real),
                clean=len(clean),max_clean=max((r['d'] for r in clean),default=''),
                max_executed=max((r['d'] for r in real),default=''),
                max_any=max((r['d'] for r in use),default='')))
    save('lineage',all_events)
    save('outputs',all_outputs)
    save('summary',summary)
if __name__=='__main__':
    main()
