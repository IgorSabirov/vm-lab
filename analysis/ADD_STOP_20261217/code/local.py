from pathlib import Path
import sys
d=Path(sys.argv[1])
src=Path('inputs/full.cpp').read_text().split('int main(')[0]
a='else if(a.code==3||(lanes==2&&a.code==12))'
b='else if((a.code==3||(lanes==2&&a.code==12))&&!(skip && (a.t[a.code==3?0:3]%K)==skip))'
assert src.count(a)==1
src=src.replace(a,b).replace('struct Ring {','struct Ring { int skip=0;')
(d/'local.cpp').write_text(src+'\n#include "local.inc"\n')
