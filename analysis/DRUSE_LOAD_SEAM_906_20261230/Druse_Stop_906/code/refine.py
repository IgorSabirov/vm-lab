"""Every split case in the periodic geometry, regardless of later outcome."""
from episodes import ROOT,merge,single
from observe import run,tags
import json,sys
def todo():
    for path in sorted((ROOT/'analyzed').glob('box_*.json')):
        if json.loads(path.read_text())['res']['D']:yield path.stem
if __name__=='__main__':
    if len(sys.argv)==1:print(*todo(),sep='\n')
    elif sys.argv[1]=='merge':
        assert len(list((ROOT/'analyzed').glob('box_*.json')))==32
        assert set(todo())==set(p.stem for p in (ROOT/'refine').glob('*.npz'))
        merge('refine','tables_refine','cache_refine')
    else:
        name=sys.argv[1]
        assert name in set(todo())
        run(name,.002,'refine')
        cache=ROOT/'cache_refine';cache.mkdir(exist_ok=True)
        single(ROOT/'refine'/(name+'.npz'),cache/(name+'.json'))
