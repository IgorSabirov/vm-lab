from pathlib import Path
import json,csv,re
p=Path(__file__).resolve().parent
def table(n):
    with (p/n).open() as f:
        yield from csv.DictReader(f)
def key(r):return int(r['d']),int(r['t'])
def code(r):
    words=r.get('x_y_code',r.get('all_nonzero_cells_x_y_s')).split()
    frame=[0]*256
    for w in words:
        x,y,s=map(int,re.split('[=,]',w))
        assert 0<=x<16 and 0<=y<16 and 1<=s<=3 and not frame[x+16*y]
        frame[x+16*y]=s
    return ''.join(map(str,frame))
def frames():
    data={key(r):code(r) for r in table('data3/both16.csv')}
    assert len(data)==80
    for path in ('data2/out16.csv','data/trace16.csv'):
        for r in table(path):
            if r.get('rule_k','2')=='2':assert data[key(r)]==code(r)
    return [[data[d,t] for t in range(-22,18)]for d in (-1,0)]
if __name__=='__main__':
    if not __debug__:raise RuntimeError('run without -O')
    result=frames()
    raw=(p.parent/'Third_906.html').read_text()
    assert json.loads(re.search(r'const frames=(.*?);',raw)[1])==result
    print('PASS: 80 two-layer snapshots and all overlaps')
