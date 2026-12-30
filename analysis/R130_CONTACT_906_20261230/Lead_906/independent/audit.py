"""Finite, discrete audit. No imports of prior code and no trajectory data."""
from collections import Counter, defaultdict
from functools import lru_cache
import csv
import hashlib
from itertools import product
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
TABLE = HERE.parent / 'freeze' / 'predictions.csv'
# Enumerate interleavings as six binary digits, in lexical order. No design import.
def starts():
    for bits in product((0,1),repeat=6):
        if sum(bits)==3:
            stream = iter('145'),iter('28A')
            yield '0'+''.join(next(stream[i]) for i in bits)


def read_word(w):
    # Each port is 0 (vacuum) or 4*name + colour, colour 1..3.
    out = []
    ia = ib = 0
    for x in w:
        m = int(x,16)
        a = (m&1)+2*((m>>2)&1)
        b = ((m>>1)&1)+2*((m>>3)&1)
        out.append((4*ia+a if a else 0,4*ib+b if b else 0))
        ia += bool(a)
        ib += bool(b)
    assert (ia,ib)==(3,3)
    return origin(tuple(out))


def origin(z):
    pivot, = [k for k,(_,b) in enumerate(z) if 0<b<4]
    return z[pivot:]+z[:pivot]


def visible(z):
    return ''.join(format((0,1,4,5)[a%4]+(0,2,8,10)[b%4],'X') for a,b in z)


def geometry(z):
    # Cut-independent matching on cyclic edges. Mark all swallowed right ends first.
    n = len(z)
    colours = tuple((a%4,b%4) for a,b in z)
    pairs = {i for i in range(n) if (colours[i],colours[(i+1)%n]) in
             (((1,0),(0,1)),((0,2),(2,0)))}
    out = []
    for i,(a,b) in enumerate(z):
        if (i-1)%n in pairs:
            continue
        if i in pairs:
            c,d = z[(i+1)%n]
            out.append((a+c,b+d))
        elif colours[i]==(1,1):
            out.extend(((a,0),(0,b)))
        elif colours[i]==(2,2):
            out.extend(((0,b),(a,0)))
        else:
            out.append((a,b))
    return tuple(out)


def shift(z,s):
    return tuple((z[(i+s)%len(z)][0],v[1]) for i,v in enumerate(z))


def colour(z,s):
    out = []
    for a,b in z:
        perm = ((0,2,3,1) if s==1 else (0,3,1,2)) if a and b else (0,2,1,3)
        out.append((a-a%4+perm[a%4],b-b%4+perm[b%4]))
    return tuple(out)


def contact(z,port,swap):
    i, = [i for i,(a,b) in enumerate(z) if a and a//4==port]
    a,b = z[i]
    if not b or a%4==b%4:
        return z,False
    if not swap:
        return z,True
    delta = b%4-a%4
    return z[:i]+((a+delta,b-delta),)+z[i+1:],True


def tick(z,s,port,swap):
    if s==1:
        z = colour(shift(geometry(z),1),1)
        z,active = contact(z,port,swap)
    else:
        z,active = contact(z,port,swap)
        z = geometry(shift(colour(z,-1),-1))
    return origin(z),active


@lru_cache(None)
def choices(z,s,port):
    stay,active = tick(z,s,port,False)
    links = (stay,tick(z,s,port,True)[0]) if active else (stay,)
    assert len(set(links))==len(links)
    for bit,u in enumerate(links):
        assert tick(u,-s,port,bool(bit))==(z,active)
    return links


def forward(front,s,p):
    return {v for z in front for v in choices(z,s,p)}


def predict(w,s):
    z = read_word(w)
    assert visible(z)==w
    lengths = set()
    distinct = set()
    for p in range(3):
        layer = {z}
        for _ in range(3):
            layer = forward(layer,s,p)
        lengths.update(map(len,layer))
        distinct.update(map(visible,layer))
    return tuple(sorted(lengths)),len(distinct)


def save(name,fields,rows):
    with (HERE/name).open('w',newline='') as f:
        writer = csv.writer(f,lineterminator='\n')
        writer.writerow(fields.split())
        writer.writerows(rows)


def main():
    words = list(starts())
    assert len(set(words))==20 and words[0]=='014528A'
    found = defaultdict(set)
    layers = []
    prefix = []
    for s in (-1,1):
        nodes = {(read_word(w),p) for w in words for p in range(3)}
        for k in range(1,14):
            nodes = {(u,p) for z,p in nodes for u in choices(z,s,p)}
            seen = {(s,visible(z)) for z,p in nodes}
            for z,p in nodes:
                found[s,visible(z)].add((z,p))
            layers.append((s,k,len(nodes),seen))
    expected = {key:predict(key[1],key[0]) for key in sorted(found)}
    generated = []
    for (s,w),(lens,_) in expected.items():
        generated.append([str(s),w,str(len(w)),'|'.join(map(str,lens)),
                          str(lens[0]) if len(lens)==1 else ''])
    with TABLE.open(newline='') as f:
        header,*rows = csv.reader(f)
    assert header=='sign word current possible prediction'.split()
    assert len(rows)==len({tuple(r[:2]) for r in rows})
    assert sorted(rows)==sorted(generated)
    counts = {}
    restricted = {}
    for s,k,n,keys in layers:
        forced = [w for w in keys if len(expected[w][0])==1]
        changing = [w for w in forced if len(w[1])!=expected[w][0][0]]
        prefix.append([s,k,n,len(keys),len(forced),len(changing)])
    save('levels.csv','sign k named_port visible forced forced_change',prefix)
    for s in (-1,1):
        keys = [t for t in expected if t[0]==s]
        forced = [t for t in keys if len(expected[t][0])==1]
        flags = [t for t in forced if expected[t][0][0]!=len(t[1])]
        # If preparation and all 13 allowed observation ages are known, not every
        # possible assignment of the selected port need have a compatible prefix.
        tighter = resolved = 0
        for t in keys:
            feasible = set()
            for z,p in found[t]:
                layer = {z}
                for k in range(3):
                    layer = forward(layer,s,p)
                feasible.update(map(len,layer))
            assert feasible<=set(expected[t][0])
            restricted[t] = tuple(sorted(feasible))
            tighter += len(feasible)<len(expected[t][0])
            resolved += len(feasible)==1 and len(expected[t][0])>1
        counts[s] = dict(keys=len(keys),forced=len(forced),forced_change=len(flags),
                         forced_even_though_multiple_final_words=sum(expected[t][1]>1 for t in forced),
                         set_sizes=dict(sorted(Counter(len(expected[t][0]) for t in keys).items())),
                         fewer_if_prefix_restricted=tighter,extra_forced_if_prefix_restricted=resolved)
    # Exhaust every start and controlled port, but collapse identical intermediate
    # states. The hit indicator counts contacts at which W could affect a later R.
    stats = []
    histories = defaultdict(set)
    for s,w,p in product((-1,1),words,range(3)):
        # Extrema of number of deterministic forecasts along any allowed path,
        # plus number of active contacts along the whole 16-tick path.
        layer = {read_word(w):(0,0,0,0)}
        first = active1 = active2 = difflen = diffword = None
        # A common first active answer is necessary for a paired comparison.
        # After it allow every combination of future answers independently.
        first_groups = {None:{read_word(w)}}
        paired_length = paired_word = None
        for k in range(1,17):
            nxt = {}
            for z,bounds in layer.items():
                edges = choices(z,s,p)
                hit = int(len(edges)>1)
                for u in edges:
                    key = (s,visible(u))
                    issued = int(k<=13 and len(expected[key][0])==1)
                    a,b,c,d = bounds
                    val = a+issued,b+issued,c+hit,d+hit
                    if u in nxt:
                        old = nxt[u]
                        val = tuple(f(x,y) for f,x,y in zip((min,max,min,max),old,val))
                    nxt[u] = val
            layer = nxt
            if k<=13:
                for z in layer:
                    key = (s,visible(z))
                    histories[key].add((w,p,k))
            updates = defaultdict(set)
            for first_bit,group in first_groups.items():
                for z in group:
                    edges = choices(z,s,p)
                    for bit,u in enumerate(edges):
                        label = bit if first_bit is None and len(edges)==2 else first_bit
                        updates[label].add(u)
            first_groups = updates
            assert set.union(*first_groups.values())==set(layer)
            if paired_word is None and any(len(set(map(visible,g)))>1 for g in first_groups.values()):
                paired_word = k
            if paired_length is None and any(len(set(map(len,g)))>1 for g in first_groups.values()):
                paired_length = k
            if k==1:
                first = sorted(set(map(visible,layer)))
            if active1 is None and max(v[3] for v in layer.values())>=1:active1=k
            if active2 is None and max(v[3] for v in layer.values())>=2:active2=k
            if diffword is None and len(set(map(visible,layer)))>1:diffword=k
            if difflen is None and len(set(map(len,layer)))>1:difflen=k
        a,b,c,d = (f(vals[i] for vals in layer.values()) for i,f in enumerate((min,max,min,max)))
        stats.append([s,w,p,'|'.join(first),len(first),a,b,c,d,active1,active2,diffword,difflen,paired_word,paired_length])
    save('starts.csv','sign initial port visible_1 n_visible_1 min_issued max_issued min_contacts max_contacts first_contact earliest_second_contact first_word_branch first_length_branch paired_word_lower_bound paired_length_lower_bound',stats)
    for s in (-1,1):
        subset = [r for r in stats if r[0]==s]
        lineage = [h for (direction,key),h in histories.items() if direction==s]
        assert len(lineage)==counts[s]['keys']
        counts[s].update(single_age=sum(len({a[2] for a in h})==1 for h in lineage),
            single_preparation=sum(len({a[0] for a in h})==1 for h in lineage),
            single_port_name=sum(len({a[1] for a in h})==1 for h in lineage),
            single_preparation_port_age=sum(len(h)==1 for h in lineage),
            paired_word_branch_impossible=sum(r[13] is None for r in subset),
            paired_length_branch_impossible=sum(r[14] is None for r in subset),
            paired_length_lower_bound=dict(sorted(Counter(r[14] for r in subset if r[14] is not None).items())),
            starts=len(subset),single_branch_at_1=sum(r[4]==1 for r in subset),
            issued_bounds_per_780=[sum(r[k] for r in subset) for k in (5,6)],
            no_contact=sum(r[8]==0 for r in subset),
            no_second_contact=sum(r[8]<2 for r in subset),
            no_length_branch=sum(r[12] is None for r in subset))
    assert set(histories)==set(expected)
    def join(values):
        return '|'.join(map(str,sorted(set(values))))
    save('ambiguity.csv','sign word starts ports ages n_origins n_terminal_words possible restricted',
        ([s,w,join(a[0] for a in h),join(a[1] for a in h),join(a[2] for a in h),len(h),
          expected[s,w][1],join(expected[s,w][0]),join(restricted[s,w])]
         for (s,w),h in sorted(histories.items())))
    summary = dict(n_design=len(words), keys=len(rows),forced=sum(bool(r[4]) for r in rows),
        sha256_predictions=hashlib.sha256(TABLE.read_bytes()).hexdigest(),
        mismatches=0,distinct_checked_transitions=choices.cache_info().currsize,by_sign=counts)
    (HERE/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary,indent=2))


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run with assertions enabled')
    main()
