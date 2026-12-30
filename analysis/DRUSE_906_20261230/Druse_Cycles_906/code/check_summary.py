"""Quick checks of the published tables and reversal digests. Standard library only."""
from pathlib import Path
import csv,json
BASE=Path(__file__).resolve().parents[1]
def rows(path):
    with (BASE/path).open(encoding='utf-8',newline='') as f:return list(csv.DictReader(f))
def read(path):return json.loads((BASE/path).read_text())
def main():
    a=read('audit.json');table=rows('tables/main.csv')
    assert len(table)==a['nodes']==120 and a['growths']==112
    assert a['parent_archive_0p_bitwise_xv']
    assert all(int(r['n40'])==2 for r in table)
    tags={r['tag'] for r in table}
    assert all(r['tag'][:-1] in tags for r in table if len(r['tag'])>2)
    for k in range(1,5):
        cohort=[r for r in table if int(r['g'])==k]
        assert len(cohort)==8*2**(k-1)
        assert abs(sum(float(r['weight']) for r in cohort)-1)<1e-12
        for metric in ['S','L','C','S130','S140']:
            val=sum(float(r[metric])*float(r['weight']) for r in cohort)
            assert abs(val-a['generations'][str(k)]['mean'][metric])<1e-12
    paths=rows('tables/robust_paths.csv')
    assert len(paths)==64
    assert {r['tag'] for r in paths if r['S']=='+++'}=={'2p010','0p110','0p111'}
    assert [r['tag'] for r in paths if all(r[v]=='+++' for v in ('S','S130','S140','same','survival_if_stable'))]==['2p010']
    for root in ('0p','0m'):
        a=read('reverse/'+root+'/reference.json'); b=read('reverse/'+root+'/decoded.json')
        assert a['bodies']==b['bodies'] and a['baths']==b['baths']
        assert a['phases']=={k:list(reversed(v)) for k,v in b['phases'].items()}
        assert sum(map(len,a['phases'].values()))==992
    print('120 bodies, 112 growths, 64 paths, 2 x 992 checked reference and decoded hashes')
if __name__=='__main__':main()
