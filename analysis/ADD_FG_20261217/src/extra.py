from pathlib import Path
import hashlib, itertools
root=Path('seeds')
def seed(n,r,d):
    return ''.join(format(sum(1<<i for i,b in enumerate(hashlib.shake_256(f'FG-v1/{n}/{r}/{j}'.encode()).digest(4)) if b<d),'x') for j in range(n))
with (root/'more4.txt').open('w') as f:
 for i in range(65536):f.write(f'z{i} X {i:04x} 32 0\n')
with (root/'moreIso.txt').open('w') as f:
 i=0
 for n in range(1,11):
    for w in itertools.product('012',repeat=n-1):
        u=''.join(w)
        if '12' not in u:
            f.write(f'iso{i} A 3{u} {n+u.count("1")*u.count("2")} 0\n')
            i+=1
with (root/'moreX.txt').open('w') as f:
 for n in [5,8,12,16,24,32]:
    for i in range(64):
        w=seed(n,i,[64,128][i%2])
        f.write(f'fresh{n}_{i} X {w} 256 1\n')
 for i in range(2):
    w=''.join(format(sum(1<<k for k in range(4) if int.from_bytes(hashlib.shake_256(f'FG-sparse/{i}/{j}/{k}'.encode()).digest(8),'little')*100<2**64),'x') for j in range(1000))
    f.write(f'sparse{i} X {w} 4096 1\n')
