"""Call the actual archived November driver on the requested four seeds, both ways."""
import json, sys
from pathlib import Path
src=Path(sys.argv[1]).resolve()
sys.path.insert(0,str(src/'ADD_C1_SCIENCE_20261117'))
import run_science
out=Path(sys.argv[2]).resolve()
out.mkdir()
run_science.HERE=out
meta=[]
for key,word in run_science.initials():
    if key.startswith('uniform_'):
        for inverse in (False,True):
            meta.append(run_science.long_trace(key,word,inverse,4096,True))
(out/'run_summary.json').write_text(json.dumps(meta,indent=2)+'\n')
