"""Lossless row-keyed supplement to the Horizon table. No external packages."""
import csv
import hashlib
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
LAB = ROOT / 'Balance906'
sys.dont_write_bytecode = True
sys.path.insert(0, str(LAB / 'charges'))
from classify import cat, counts, parity, D, Q

if not __debug__:
    raise RuntimeError('Assertions required')


def phi(w):
    return sum((((x >> 1) & 1) - (x & 1)) * (cat(w[i-1]) - cat(w[(i+1) % len(w)]))
               for i, x in enumerate(w))


def export(source, target):
    total = 0
    with (LAB/'results/lower.csv').open() as small:
        refs = list(csv.DictReader(small))
    with source.open(encoding='ascii', newline='') as rows, target.open('x', encoding='ascii', newline='') as out:
        lines = csv.reader(rows)
        assert next(lines) == 'n,word,F,P,M,C,R,H,dC,dR,support,support_F,T,T_rot'.split(',')
        out.write('n,word,Xi,Pi,D,Phi_before,Phi_after_D,dXi_D,dXi_Q_after_D,Pi_W\n')
        for n, ref in enumerate(refs, 1):
            pi_ones = flips = dq = dd = 0
            hist = [0]*5
            for i in range(16**n):
                k, word, f, proj, m, c, r, h, dc, dr, mask, maskf, t, tr = next(lines)
                assert int(k)==n and word==f'{i:0{n}X}'
                w = tuple(int(x,16) for x in word)
                d = D(w)
                fw = Q(d)
                assert fw == tuple(int(x,16) for x in f)
                xi = int(c)-int(r)
                pi = parity(w)
                assert pi == parity(fw) == parity(tuple(int(x,16) for x in proj))
                j, a, b, l = counts(d)
                assert (j,l)==(int(m),int(h)) and dc==dr
                p, pd = phi(w), phi(d)
                delta = a-b-xi
                assert delta == pd
                mirrored = tuple(((x&5)<<1)|((x&10)>>1) for x in w[::-1])
                pi_w = parity(mirrored)
                assert pi_w == (pi+j+l+xi)%2
                pi_ones += pi
                flips += pi != pi_w
                dq += p != 0
                dd += delta != 0
                hist[delta+2] += 1
                dw = ''.join('0123456789ABCDEF'[x] for x in d)
                out.write(f'{n},{word},{xi},{pi},{dw},{p},{pd},{delta},{-pd},{pi_w}\n')
            assert [int(ref[x]) for x in ('inputs','Pi1','Pi_flip_reflection','D_changes_Z','Q_changes_Z')] == [16**n,pi_ones,flips,dd,dq]
            assert [int(ref['D_delta'+x]) for x in ('_minus2','_minus1','0','1','2')] == hist
            total += 16**n
            print(f'Balance n={n}, Pi=1: {pi_ones}, reflection flips: {flips}', flush=True)
        assert next(lines,None) is None and total==1118480
    with target.open('rb') as src:
        sha = hashlib.sha256()
        for block in iter(lambda: src.read(1048576), b''):
            sha.update(block)
    print(f'{target.name}: rows={total} bytes={target.stat().st_size} sha256={sha.hexdigest()}')


if __name__ == '__main__':
    export(Path(sys.argv[1]), Path(sys.argv[2]))
