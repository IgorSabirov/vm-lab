#!/usr/bin/env python3
"""Public Python interface and CLI for unified Arrighi–Vlasov 906."""
import argparse
import hashlib
import json
from pathlib import Path
from analysis.R130_UNIFIED_906_20270101 import kernel, tagged
from analysis.R130_UNIFIED_906_20270101.kernel import BITS, FULL, WORDS, Engine, run, paths
from analysis.R130_UNIFIED_906_20270101.api import (
    deterministic, TaggedRing, named, word, step, undo, two_rows,
)

VERSION="906.1"
ROOT=Path(kernel.__file__).parent

def fingerprint():
    digest=hashlib.sha256()
    for name in ("kernel.py","lower.py","ports.py","sim.py","crystal.py","dynamics.cpp"):
        digest.update(name.encode()+b"\0"+(ROOT/name).read_bytes())
    return digest.hexdigest()

def one(args):
    opts=vars(args)
    upper=WORDS[args.case] if args.case else args.upper
    if args.mode=="lower":
        if not args.lower or upper: raise ValueError("lower mode requires only --lower")
        upper="0"*len(args.lower)
    if not upper: raise ValueError("provide --upper or --case")
    if args.mode!="full" and any(opts[k] is not None for k in ("mask","cut","width","probe","seed","omit","motion","swap")):
        raise ValueError("interventions and probe options apply to full mode only")
    for s in ((1,-1) if args.sign=="both" else (int(args.sign),)):
        if args.mode=="full":
            kwargs={k:opts[k] for k in ("mask","cut","width","probe","seed","motion","swap") if opts[k] is not None}
            off={}
            for item in (args.omit or []):
                t,v=item.split("=")
                off[int(t)]=off.get(int(t),"")+v
            rows=run(upper,args.lower,s,args.steps,omit=off,**kwargs)
        else:
            law=args.mode if args.mode in ("S","C1") else "G"
            rows=deterministic(upper,args.lower,s,args.steps,law,args.mode=="tagged")
        for r in rows:
            print(json.dumps(dict(version=VERSION,mode=args.mode,**r),ensure_ascii=False),flush=True)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--version",action="version",version=f"{VERSION} {fingerprint()}")
    sub=parser.add_subparsers(dest="action",required=True)
    p=sub.add_parser("run",help="emit one JSON record per step per ray")
    g=p.add_mutually_exclusive_group()
    g.add_argument("--case",choices=tuple(WORDS))
    g.add_argument("--upper",help="hex word, including leading zeroes")
    p.add_argument("--lower",default="",help="hex word, right-padded with zeroes")
    p.add_argument("--sign",choices=("1","-1","both"),default="both")
    p.add_argument("--steps",type=int,default=9)
    p.add_argument("--mode",choices=("full","G","tagged","lower","S","C1"),default="full")
    p.add_argument("--mask",type=int,help=f"bits from LSB {BITS}, default {FULL}")
    p.add_argument("--no-transport",dest="motion",action="store_false",default=None)
    p.add_argument("--no-swap",dest="swap",action="store_false",default=None)
    p.add_argument("--omit",action="append",help="one-based omission, e.g. 6=R or 1=DW")
    for k in ("cut","width","probe","seed"):p.add_argument("--"+k,type=int)
    p=sub.add_parser("pack",help="verify the snapshot and package all local and shared inputs")
    p.add_argument("--out",type=Path,default=Path("Hybrid906_1.zip"))
    for stage in ("check","tags","probes","timing","structural","cube","effects","external","summary","all"):
        p=sub.add_parser(stage)
        p.add_argument("--out",type=Path,default=Path("results906"))
        p.add_argument("--jobs",type=int,default=2)
    a=parser.parse_args()
    if not __debug__:parser.error("run without -O")
    if a.action=="pack":
        from analysis.R130_UNIFIED_906_20270101.package import pack
        print(json.dumps(pack(a.out)))
        return
    if a.action=="run":
        try: return one(a)
        except ValueError as ex: parser.error(str(ex))
    if a.jobs<1:parser.error("--jobs must be positive")
    from analysis.R130_UNIFIED_906_20270101.pipeline import execute
    execute(a.action,a.out,a.jobs,VERSION,fingerprint())

if __name__=="__main__":
    main()
