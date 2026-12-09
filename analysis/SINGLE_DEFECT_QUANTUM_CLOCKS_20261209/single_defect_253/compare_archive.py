"""Compare center filling at integer times to the original #253, L=40 archive."""
import argparse,json
from pathlib import Path
import io,gzip,tarfile
import numpy as np
from run import OUT
def main():
    p=argparse.ArgumentParser()
    p.add_argument("upstream",type=Path,help="Path to the original qhole/evolution/results/de67995f... directory")
    folder=p.parse_args().upstream
    rows=[]
    for h in (.04,.02,.01,.005):
        matches=list(folder.glob(f"layers_5.4w1.6h0.47-dx{h:g}-b40-e0.tgz"))
        case=np.genfromtxt(OUT/f"scan_d0.47_x{h:g}_s0.csv",delimiter=",",names=True)
        with tarfile.open(matches[0]) as z:
            member=next(x for x in z if x.name.endswith("profiles.csv.gz"))
            a=np.genfromtxt(io.BytesIO(gzip.decompress(z.extractfile(member).read())),names=True,delimiter=",")
        errors=[];samples=[]
        for t in np.unique(a["t"]):
            if t>case["t"][-1]:continue
            s=a[a["t"]==t];n=s["re"]**2+s["im"]**2
            d=np.interp(5.4,s['i']*h,n)/n[-1]
            ours=np.interp(t,case["t"],case["density"])
            errors.append(abs(ours-d));samples.append([float(t),float(d),float(ours)])
        rows.append(dict(dx=h,max_absolute_diff=max(errors),samples=samples))
    (OUT/"archive_comparison.json").write_text(json.dumps(rows,indent=2))
    print([(a["dx"],a["max_absolute_diff"]) for a in rows])
if __name__=='__main__': main()
