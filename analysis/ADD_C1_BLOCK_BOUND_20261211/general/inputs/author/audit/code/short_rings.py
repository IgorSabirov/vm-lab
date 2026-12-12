"""Finite audit by cyclic edge subdivision and transport of individually labelled ports."""
import csv, gzip, itertools, json, math, sys
from pathlib import Path
from collections import Counter

def labels(word):
    return [(i+1 if x&1 else 0,i+1 if x&2 else 0) for i,x in enumerate(word)]

def advance(state):
    length=len(state)
    merge={i for i,(a,b) in enumerate(state) if a and not b
           and not state[(i+1)%length][0] and state[(i+1)%length][1]}
    removed={(i+1)%length for i in merge}
    children=[]
    for i,(a,b) in enumerate(state):
        if i in removed:
            continue
        if i in merge:
            children.append((a,state[(i+1)%length][1]))
        elif a and b:
            children.extend(((a,0),(0,b)))
        else:
            children.append((a,b))
    # New sites are edges: left b and right a meet on the common edge.
    edges=[(right[0],left[1]) for left,right in zip(children,children[1:]+children[:1])]
    return edges,len(merge)

def lookup(state,port):
    return {cell[port]:i for i,cell in enumerate(state) if cell[port]}

def shortest_rotation(word):
    return min(word[i:]+word[:i] for i in range(len(word)))

def check_distances(state,nxt):
    old_a,old_b=lookup(state,0),lookup(state,1)
    new_a,new_b=lookup(nxt,0),lookup(nxt,1)
    assert old_a.keys()==new_a.keys() and old_b.keys()==new_b.keys()
    tests=Counter()
    for a,j in old_a.items():
        for b,i in old_b.items():
            d=(j-i)%len(state)
            actual=(new_a[a]-new_b[b])%len(nxt)
            if d:
                interior=[state[(i+k)%len(state)] for k in range(1,d)]
                expected=d-1+sum(bool(x and y) for x,y in interior)
                tests['separated_pairs']+=1
            else:
                expected=len(nxt)-2
                tests['coincident_pairs']+=1
            assert actual==expected,(state,a,b,actual,expected)
    return tests

def trajectory(word,steps):
    state=labels(word)
    sizes=[len(state)]
    mergers=[]
    for _ in range(steps):
        state,count=advance(state)
        mergers.append(count)
        sizes.append(len(state))
    return sizes,mergers

def main(out):
    sums=Counter()
    by_length=[]
    distribution=Counter()
    extreme={}
    horizon=64
    with (out/'class_rows.csv').open('w',newline='') as cls, gzip.GzipFile(filename=str(out/'windows.csv.gz'),mode='wb',mtime=0) as raw:
        table=csv.writer(cls); table.writerow(('word','n_a','n_b','extinction','complete_windows','max_gain'))
        raw.write(b'word,t,L_t,t_end,L_end,gain,n_a_n_b\n')
        for n in range(1,8):
            stat=Counter()
            for word in itertools.product(range(4),repeat=n):
                stat['all_words']+=1
                state=labels(word)
                nxt,merges=advance(state)
                if not merges:
                    stat['merger_free_inputs']+=1
                    stat.update(check_distances(state,nxt))
                if shortest_rotation(word)!=word:
                    continue
                stat['rotation_classes']+=1
                na=sum(bool(x&1) for x in word); nb=sum(bool(x&2) for x in word)
                sizes,mergers=trajectory(word,horizon)
                extinction=next(i for i,c in enumerate(mergers) if c==0)
                assert not any(mergers[extinction:])
                name=''.join(map(str,word)); gains=[]
                if na*nb:
                    stat['classes_with_both_types']+=1
                    for t in range(extinction,horizon+1):
                        end=t+sizes[t]
                        if end>horizon:
                            continue
                        gain=sizes[end]-sizes[t]
                        if not 1<=gain<=na*nb:
                            stat['violations']+=1
                        if gain==na*nb:
                            stat['attain_upper']+=1
                            extreme.setdefault(str(na*nb),[name,t,gain])
                        if gain==1:
                            stat['attain_lower']+=1
                        gains.append(gain)
                        distribution[gain]+=1
                        raw.write(f'{name},{t},{sizes[t]},{end},{sizes[end]},{gain},{na*nb}\n'.encode())
                else:
                    assert max(sizes)==min(sizes)
                stat['block_windows']+=len(gains)
                sums['latest_extinction']=max(sums['latest_extinction'],extinction)
                table.writerow([name,na,nb,extinction,len(gains),max(gains,default=0)])
            burnside=sum(4**math.gcd(n,j) for j in range(n))//n
            assert burnside==stat['rotation_classes']
            by_length.append(dict(length=n,**stat))
            sums.update(stat)
    controls={}
    for word in [(3,), (1,2), (1,), (2,)]:
        sizes,merges=trajectory(word,5)
        controls[str(word)]={'L':sizes,'mergers':merges}
    # Independent exact check through 20,000 steps. In the one-pair sector
    # keep the two positions and ring length; only a coincidence changes L.
    final={}
    for initial in (1,4,16):
        length=initial; a=b=0; k=0
        for t in range(20000):
            predicted=k*initial+k*(k-1)//2
            assert (a==b)==(t==predicted)
            if a==b:
                length+=1; b+=1; k+=1
            a=(a-1)%length
        final[initial]=length
    data=dict(totals=dict(sums),by_length=by_length,gain_histogram=dict(distribution),
              upper_witnesses=extreme,controls=controls,two_particle_final=final)
    (out/'short.json').write_text(json.dumps(data,indent=2)+'\n')

if __name__=='__main__':
    main(Path(sys.argv[1]))
