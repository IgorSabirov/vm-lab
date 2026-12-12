"""Recompute the exact list of windows with the independent sparse-port engine."""
import csv, gzip, itertools, json, sys
from pathlib import Path
from long_sparse import advance
def main(out):
    classes={}; windows=0; last=None
    with gzip.open(out/'short/windows.csv.gz','rt') as f:
        rows=csv.DictReader(f)
        for word,group in itertools.groupby(rows,key=lambda row:row['word']):
            assert word not in classes
            a={i for i,x in enumerate(word) if int(x)&1}
            b={i for i,x in enumerate(word) if int(x)&2}
            pairs=len(a)*len(b); n=len(word)
            sizes=[n]; counts=[]
            for _ in range(64):
                n,a,b,s,m=advance(n,a,b,False)
                sizes.append(n);counts.append(m)
            first_free=counts.index(0)
            assert not any(counts[first_free:])
            expected=[(t,sizes[t],t+sizes[t],sizes[t+sizes[t]],sizes[t+sizes[t]]-sizes[t],pairs)
                      for t in range(first_free,65) if t+sizes[t]<=64]
            fields=('t','L_t','t_end','L_end','gain','n_a_n_b')
            observed=[tuple(int(row[k]) for k in fields) for row in group]
            assert observed==expected,word
            assert all(1<=x[-2]<=pairs for x in expected)
            windows+=len(expected);classes[word]=len(expected)
    (out/'two_engines.json').write_text(json.dumps({'classes_with_at_least_one_window':len(classes),'windows_matched_in_all_six_columns':windows},indent=2)+'\n')
if __name__=='__main__':main(Path(sys.argv[1]))
