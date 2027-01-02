"""Independent old vs new comparison, directly from the original Q7 archive."""
from collections import defaultdict
import csv
import hashlib
from io import TextIOWrapper
import json
from pathlib import Path
import sys
import zipfile

HERE = Path(__file__).resolve().parent
OLD = HERE / 'Q7_Memory906.zip'
REF = HERE.parent / 'verification_906_3'
BASIC = {'base','k025','k1','r1','r3','h1','h05','u224','u225'}
BASIC.update(f'site{i}' for i in range(2,8))
BASIC.update(f'gas{i}' for i in range(1,6))
SKIP = {'zero','no_qd','no_rd','no_rq','combined1','combined2','combined3','combined4'}


def compare(path):
    if hashlib.sha256(OLD.read_bytes()).hexdigest() != '1bab4b397ae9e305760abcf4b8c124d72f83851bef8d358df573d813dd45bd29':
        raise ValueError('Q7 snapshot changed')
    val = defaultdict(dict)
    with path.open(newline='') as stream:
        for r in csv.DictReader(stream):
            for m in ['10','15','58','63']:
                key = r['word'],r['sign'],m
                data = val[r['case']]
                if key in data:
                    raise ValueError('duplicate current weight')
                data[key] = float(r['W'+m])
    if not (len(val)==57 and BASIC|SKIP <= val.keys() and all(len(w)==280 for w in val.values())):
        raise ValueError('expected full 906.3 table')
    result = {}
    with zipfile.ZipFile(OLD) as z:
        for case in sorted(val.keys()-SKIP):
            parent = 'controls' if case=='V_base' else 'data'
            with z.open(f'Main/{parent}/{case}.csv') as stream:
                old = list(csv.DictReader(TextIOWrapper(stream,encoding='utf8',newline='')))
            anchor = {(r['word'],r['s'],r['mask']):float(r['W']) for r in old}
            if len(old)!=280 or anchor.keys()!=val[case].keys():
                raise ValueError(f'wrong controls for {case}')
            errors = [abs(v-anchor[k]) for k,v in val[case].items()]
            if any(not e<=1e-9 for e in errors):
                raise ValueError(f'{case} {max(errors)}')
            result[case] = max(errors)
    return dict(reference_cases=len(BASIC),reference_weights=280*len(BASIC),
                max_reference_error=max(result[k] for k in BASIC),
                common_cases=len(result),common_weights=280*len(result),
                max_error=max(result.values()),by_case=result)


if __name__=='__main__':
    source = Path(sys.argv[1]) if len(sys.argv)>1 else REF/'weights.csv'
    print(json.dumps(compare(source),sort_keys=True,indent=2))
