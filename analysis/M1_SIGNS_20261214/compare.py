import hashlib,sys,pathlib,csv
p=pathlib.Path(sys.argv[1]).resolve()
q=pathlib.Path(__file__).resolve().parent
w=csv.writer(sys.stdout)
w.writerow(['file','n_rows_including_header','first_different_line_or_zero','sha256_reference','sha256_rerun'])
failed=0
for f in sorted((p/'results').glob('*'))+[p/'M1_signs.png',p/'M1_signs.html']:
    rel=f.relative_to(p)
    a=f.read_bytes();b=(q/rel).read_bytes()
    n=1;d=int(a!=b)
    if f.suffix=='.csv':
        A=a.splitlines();B=b.splitlines();n=max(len(A),len(B))
        d=next((j+1 for j in range(n) if A[j:j+1]!=B[j:j+1]),0)
    w.writerow([str(rel),n,d,hashlib.sha256(a).hexdigest(),hashlib.sha256(b).hexdigest()])
    failed+=a!=b
if failed:raise SystemExit('Byte-level mismatch. Compare numerical tolerances for other versions and machines.')
