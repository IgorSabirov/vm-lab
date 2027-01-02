"""Decode the generated records. Verify all cells, marginals and third moments."""
import csv
from collections import Counter
from fractions import Fraction
from pathlib import Path
import numpy as np


def word_check(law, n, data):
    # Second implementation, using rotations of both nibble rows, without
    # constructing output words. gamma counts permitted rewrites on each edge.
    def gamma(g, w):
        v = np.where(w == 0, g, 255)
        nxt = np.roll(v, -1, axis=1)
        s = (v == 3) | (v == 12)
        j = ((v == 1) & (nxt == 2)) | ((v == 8) & (nxt == 4))
        return s.sum(axis=1, dtype=np.int16) - j.sum(axis=1, dtype=np.int16)

    # Inverse of Q moves A one site to the right.
    def shift(v):
        return (v & 10) | np.roll(v & 5, 1, axis=1)

    def inverse(c):
        a,b = c & 5,c & 10
        if law == "G" and a and b:
            return {1:5,4:1,5:4}[a] + {2:10,8:2,10:8}[b]
        return {0:0,1:4,4:1,5:5}[a] + {0:0,2:8,8:2,10:10}[b]

    colors = np.array(list(map(inverse, range(16))), dtype=np.uint8)
    block = 1 << 17
    for start in range(0,len(data),block):
        stop = min(start+block, len(data))
        rows = np.arange(start,stop,dtype='<u4').view(np.uint8).reshape(-1,4)[:,:n]
        g,w = rows & 15, rows >> 4
        p,f = gamma(shift(colors[g]),shift(w)), gamma(g,w)
        expected = 16*(p+1)+(f+1)
        mismatch = np.flatnonzero(data[start:stop] != expected)
        if mismatch.size:
            raise ValueError(f"{law} n={n} first mismatch at code {start+int(mismatch[0])}")


def main():
    saved = {}
    for line in Path('check.log').read_text().splitlines():
        if line.startswith('cell iid '):
            _,_,law,n,p,f,v = line.split()
            saved.setdefault((law,int(n)),Counter())[int(p),int(f)] = int(v)
    with open('joint.csv','w',encoding='utf-8',newline='') as stream:
        writer=csv.writer(stream,lineterminator='\n')
        writer.writerow(['law','n','p','f','count','count_transpose','difference'])
        for law in 'SG':
            for n in (2,3):
                data=np.fromfile(f'{law}{n}.bin',dtype=np.uint8)
                assert data.size==256**n
                word_check(law,n,data)
                counts=np.bincount(data,minlength=256)
                table=Counter({(k//16-1,k%16-1):int(v) for k,v in enumerate(counts) if v})
                assert table==saved[law,n]
                for p in range(-1,n+1):
                    assert sum(table[p,f]-table[f,p] for f in range(-1,n+1))==0
                    for f in range(-1,n+1):
                        a,b=table[p,f],table[f,p]
                        if law=='S': assert a==b
                        writer.writerow([law,n,p,f,a,b,a-b])
                cube=Fraction(sum((p-f)**3*v for (p,f),v in table.items()),n*data.size)
                print(law,n,data.size,"verified, C3 =",cube)
if __name__=='__main__':
    main()
