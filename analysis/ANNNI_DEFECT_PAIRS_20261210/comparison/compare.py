"""Compare sector tables printed by the two Fourier conventions with the bit check."""
import csv
import re
from pathlib import Path

ROOT=Path(__file__).resolve().parent


def load_table(text):
    table={}
    L=None
    for line in text.splitlines():
        if line.endswith('==== 20'):
            L=20
        elif line.endswith('==== 24'):
            L=24
        match=re.match(r'\s*m=\s*(\d+) P=([+-]\d+) n=(\d+)\s+(.+)',line)
        if match and L is not None:
            m,eta,n=map(int,match.groups()[:3])
            for i,v in enumerate(re.findall(r'[-+]?(?:\d+\.\d+|\d+)(?:e[+-]?\d+)?',match[4])[:n]):
                table[L,m,eta,i+1]=float(v)
    return table


if __name__=='__main__':
    original=load_table((ROOT/'grok_original.txt').read_text())
    fixed=load_table((ROOT/'grok_fixed.txt').read_text())
    assert len(original)==len(fixed)==160
    with (ROOT/'phase_check.csv').open() as f:
        all_rows=list(csv.DictReader(f))
    for L in [20,24]:
        errors=[]; replay=[]; refs=[]
        for row in all_rows:
            key=tuple(int(row[k]) for k in ('L','m','eta','index'))
            if key[0]!=L: continue
            ref=float(row['mu_bit_space'])
            errors.append(abs(original[key]-ref))
            replay.append(abs(original[key]-float(row['mu_mismatched_phase'])))
            refs.append(abs(fixed[key]-ref))
        print(f'L={L}: wrong={sum(e>1e-8 for e in errors)}/{len(errors)} '
              f'max_original={max(errors):.12g} simulated_phase_error={max(replay):.3g} '
              f'max_patched={max(refs):.3g}')
