"""Reconstruct cyclic trajectories from sparse sets of occupied ports."""
from bisect import bisect_left
import csv, gzip, io, json, math, sys
from pathlib import Path

def fusions(length,a,b):
    return {i for i in a-b if (i+1)%length in b-a}

def interact(length,a,b):
    # Choose a cut outside fused pairs. Subsequent comparisons allow rotation.
    merges=fusions(length,a,b)
    if length-1 in merges:
        a={(i+1)%length for i in a}
        b={(i+1)%length for i in b}
        merges={(i+1)%length for i in merges}
    split=a&b
    deleted={i+1 for i in merges}
    plus,minus=sorted(split),sorted(deleted)
    def offset(i):
        return i+bisect_left(plus,i)-bisect_left(minus,i)
    next_a={offset(i) for i in a}
    next_b={offset(i)+(i in split)-(i in deleted) for i in b}
    return length+len(plus)-len(minus),next_a,next_b,len(plus),len(minus)

def advance(length,a,b,backward):
    if backward:
        return interact(length,{(i+1)%length for i in a},b)
    n,a,b,s,m=interact(length,a,b)
    return n,{(i-1)%n for i in a},b,s,m

def entropy(n,p):
    return math.log(math.comb(2*n,p))

def main(inputs,out):
    summary=[]; errors=[]
    with gzip.open(out/'trajectory_comparison.csv.gz','wt',newline='') as stream:
        writer=csv.writer(stream)
        writer.writerow(['seed','signed_t','branch','L_archive','L_ind','S_archive','S_ind','abs_error','atol'])
        for seed in range(202611170,202611174):
            times={}; sizes=[]; initial_words=[]
            for branch in ('backward','forward'):
                base=f'uniform_{seed}_{branch}'
                with gzip.open(inputs/(base+'_words.json.gz'),'rt') as f: words=json.load(f)
                start=words['initial']; initial_words.append(start); length=len(start)
                a={i for i,x in enumerate(start) if x&1}; b={i for i,x in enumerate(start) if x&2}
                na,nb=len(a),len(b); peak=(0.,0); errs=0
                with gzip.open(inputs/(base+'.csv.gz'),'rt') as f: rows=list(csv.DictReader(f))
                assert len(rows)==4097
                for t,row in enumerate(rows):
                    predicted=entropy(length,na+nb)
                    terms=(2*length+1,na+nb+1,2*length-na-nb+1)
                    tol=max(1e-12,8*sum(math.ulp(math.lgamma(q)) for q in terms))
                    actual=float(row['S_global']); diff=abs(actual-predicted)
                    if diff>peak[0]: peak=(diff,t)
                    signed_t=(-t if branch=='backward' else t)
                    if signed_t in times:
                        assert times[signed_t]==(length,actual)
                    times[signed_t]=length,actual
                    writer.writerow([seed,signed_t,branch,row['L'],length,actual,predicted,diff,tol])
                    expected=(t,length,len(a),len(b),len(fusions(length,a,b)))
                    observed=tuple(int(row[k]) for k in ('t','L','na','nb','n_f'))
                    if expected!=observed or diff>tol:
                        errors.append([base,t,'state or entropy',expected,observed,diff,tol]);errs+=1
                    if t<4096:
                        length,a,b,s,m=advance(length,a,b,branch=='backward')
                        if (s,m)!=(int(row['split_next']),int(row['merge_next'])):
                            errors.append([base,t,'events',s,m,row['split_next'],row['merge_next']]);errs+=1
                end=bytes((i in a)+2*(i in b) for i in range(length)); want=bytes(words['final'])
                aligned=len(end)==len(want) and want in end+end
                if not aligned: errors.append([base,'endpoint'])
                sizes.append(dict(branch=branch,final_L=length,final_matches_mod_rotation=aligned,
                                  max_abs_entropy_error=peak[0],at_step=peak[1],failures=errs))
            assert initial_words[0]==initial_words[1]
            min_l=min(x[0] for x in times.values()); min_s=min(x[1] for x in times.values())
            summary.append(dict(seed=seed,n_a=na,n_b=nb,branches=sizes,unique_times=len(times),
                 min_L=min_l,min_S=min_s,L_min_times=sorted(t for t,x in times.items() if x[0]==min_l),
                 S_min_times=sorted(t for t,x in times.items() if x[1]==min_s)))
    (out/'long.json').write_text(json.dumps({'seeds':summary,'issues':errors},indent=2)+'\n')
    if errors: raise SystemExit(1)
if __name__=='__main__': main(Path(sys.argv[1]),Path(sys.argv[2]))
