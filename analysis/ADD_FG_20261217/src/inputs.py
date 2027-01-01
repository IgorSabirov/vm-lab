from pathlib import Path
from collections import Counter
def getsets():
    seeds=Path('seeds')
    sets={f.stem:f.read_text().splitlines() for f in sorted(seeds.glob('*.txt'))}
    sets['extend']=[' '.join([k.replace('main','long'),r,w,'1024','1']) for n,rows in list(sets.items()) if n.startswith('main1024') for k,r,w,T,flag in map(str.split,rows) if int(T)<1024]
    return sets
if __name__=='__main__':
 for key,rows in getsets().items():print(key,len(rows))
