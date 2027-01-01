"""Run two functions from the DW paper only, without the NR/MCMC stack."""
import json, ast
import numpy as np
from pathlib import Path
code = ast.parse(Path('6_DW_ratio.py').read_text())
keep = [n for n in code.body if (isinstance(n,ast.FunctionDef) and n.name in {'load_content','dropout_times'}) or
        (isinstance(n,ast.Assign) and isinstance(n.targets[0],ast.Name) and n.targets[0].id=='DW_MODE')]
assert len(keep)==3
scope={'np':np,'json':json}
exec(compile(ast.Module(keep, type_ignores=[]),'6_DW_ratio.py','exec'),scope)
out={}
for i in range(1,13):
    name=f'{i:04d}'
    times,modes,mass,spin,_ = scope['load_content'](name)
    out[name]=scope['dropout_times'](times,modes)
print(json.dumps(out,indent=2))
