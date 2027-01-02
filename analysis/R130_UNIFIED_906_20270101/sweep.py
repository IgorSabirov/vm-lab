"""Generate the complete internal cube, its Parts projection and the inert control."""
import csv
import hashlib
import itertools
from concurrent.futures import ProcessPoolExecutor
from contextlib import ExitStack
from pathlib import Path
from .kernel import OBS, Engine, WORDS, paths, prepare

HEADER = "word sign cut lower mask j".split()+OBS
PARTS = "word sign cut lower vq wr j field".split()+OBS

def block(key):
    word,sign,cut = key
    H = Engine(WORDS[word])
    result = []
    # One row per projection of a common path expansion, no fitting or sampling.
    # Reuse only identical preparations and dynamical switches.
    memo = {}
    for target in ("328","B20"):
        for bits in range(256):
            mask = (bits & 127) | ((bits & 128)<<1)
            lo = prepare(target,mask)
            sig = (lo,mask & ~12)
            if sig not in memo:
                memo[sig] = list(paths(H,H.init(cut,lo),sign,mask))
            for j,f,*row in memo[sig]:
                result.append((*key,target,mask+128*f,j,*row))
    H.names_move.cache_clear()
    return result

def project(r):
    w,s,i,target,m,j,*row = r
    return (w,s,i,target if m&12 else "000",m&3,(m>>5)&3,j,(m>>7)&1,*row)

def sweep(outdir,jobs):
    from . import crystal  # compile once on fork-based systems
    dest=Path(outdir)
    dest.mkdir(exist_ok=True,parents=True)
    names=["expanded","micro","inert"]
    paths_out=[dest/(n+".csv") for n in names]
    with ExitStack() as stack:
        writers=[csv.writer(stack.enter_context(p.open("w",newline="")),lineterminator="\n") for p in paths_out]
        expanded,micro,inert=writers
        for writer,header in zip(writers,[HEADER,PARTS,PARTS]):
            writer.writerow(header)
        todo=list(itertools.product("AB",(1,-1),range(24)))
        with ProcessPoolExecutor(jobs) as pool:
            for i,rows in enumerate(pool.map(block,todo),1):
                assert len(rows)==2*512*9
                expanded.writerows(rows)
                for r in rows:
                    m=r[4]
                    if (m&256) and ((m&28)==28 or ((m&28)==0 and r[3]=="328")):
                        micro.writerow(project(r))
                    if m==511-16:
                        inert.writerow(project(r))
                if i%12==0:print("cube",i,"/",len(todo),flush=True)
    return {p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in paths_out}
