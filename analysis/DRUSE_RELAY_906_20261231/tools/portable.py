#!/usr/bin/env python3
"""Preserve the GCC 14 AVX-512 LJ reduction on CPUs without AVX-512F.

Run on a disposable working copy of contact/LJfast/md.cpp, before compiling
with -ffp-contract=off and without fast-math. Do not patch seam/md.cpp:
the published seam and cavity calculations use its scalar force reduction.
This changes only the second AVX-512 block, never the thermostat or API.
"""
import argparse
import hashlib
import os
from pathlib import Path
import stat
import subprocess
import tempfile

BLOCK = b"#ifdef __AVX512F__"
EXPECTED = "fed1f630c9256b63b6afbc476cc876356e36e01d98b0db7539751ebcc9eb39c3"
PORTABLE = b"""      // Portable eight-lane reduction for the 906 LJ trajectory.
      if(!Energy && end-j0>=8){
        double SX[8]={},SY[8]={},SZ[8]={};
        for(;j0+8<=end;j0+=8){
          for(int k=0;k<8;k++){
            const int j=neigh[j0+k];
            const double A=x[i]-x[j],B=y[i]-y[j],D=z[i]-z[j];
            const double R=A*A+B*B+D*D;
            const double q=1./R, l=q*q*q;
            const double g=(R<c*c) ? 24.*l*(2.*l-1.)*q+shift/sqrt(R) : 0.;
            const double a=g*A,b=g*B,d=g*D;
            SX[k]+=a; SY[k]+=b; SZ[k]+=d;
            fx[j]-=a; fy[j]-=b; fz[j]-=d;
          }
        }
        // GCC 14 _mm512_reduce_add_pd: first add the high and low
        // four-lane halves, then the high and low pairs, then both lanes.
        auto reduce8=[](const double *u){
          const double t0=u[4]+u[0],t1=u[5]+u[1];
          const double t2=u[6]+u[2],t3=u[7]+u[3];
          return (t2+t0)+(t3+t1);
        };
        sx=reduce8(SX);sy=reduce8(SY);sz=reduce8(SZ);
      }"""


def native_avx512f():
    # Match the actual feature guard used by the package's g++ build.
    command = ["g++", "-march=native", "-dM", "-E", "-x", "c++", "-"]
    macros = subprocess.check_output(command, input=b"")
    return any(s.startswith(b"#define __AVX512F__ ") for s in macros.splitlines())


def patch(path, force=False):
    path = Path(path)
    if path.is_symlink() or not path.is_file():
        raise ValueError(f"Expected a regular working-copy file: {path}")
    original = path.read_bytes()
    if PORTABLE in original:
        return "already portable"
    if not force and native_avx512f():
        return "native AVX-512F available, unchanged"
    if original.count(BLOCK) != 2:
        raise ValueError("Unexpected AVX-512 guards, source unchanged")
    start = original.rindex(BLOCK)
    end = original.index(b"#endif", start) + len(b"#endif")
    if hashlib.sha256(original[start:end]).hexdigest() != EXPECTED:
        raise ValueError("Unknown force loop, source unchanged")
    with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as f:
        replacement = Path(f.name)
        f.write(original[:start] + PORTABLE + original[end:])
    try:
        # Atomic replacement also leaves the target of an input hardlink intact.
        replacement.chmod(stat.S_IMODE(path.stat().st_mode))
        os.replace(replacement, path)
    finally:
        replacement.unlink(missing_ok=True)
    return "portable GCC eight-lane reduction installed"


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("source", type=Path, help="Working copy of contact/LJfast/md.cpp")
    cli.add_argument("--force", action="store_true", help="Exercise the portable path on AVX-512F CPUs too")
    args = cli.parse_args()
    print(args.source, patch(args.source, args.force))
