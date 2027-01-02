"""Independent checks after simulation. CLI accepts a fresh joint-rebuild directory."""
import csv
from itertools import combinations
import json
import math
from pathlib import Path
import sys
import unittest

from .identity import fingerprint

REF = Path(__file__).parent / "verification_906_3"
WORDS = {''.join(a) for a in combinations('1234567',3)}
EPS = 1.e-9


def _index(path, keys):
    with path.open(encoding='utf8',newline='') as f:
        rows=list(csv.DictReader(f))
    out={tuple(row[k] for k in keys):row for row in rows}
    if not out or len(rows)!=len(out):
        raise ValueError(f'empty table or duplicate key in {path}')
    return out


def _compare(actual, expected):
    if actual.keys()!=expected.keys():
        raise ValueError('column mismatch')
    for key,x in actual.items():
        y=expected[key]
        if x==y:
            continue
        if key in {'case','sign','word','status','ref_status','experiment'} or not abs(float(x)-float(y))<=EPS:
            raise ValueError((key,x,y))


def validate(root, mode):
    reference=REF
    expected=_index(reference/'ranks.csv',('case','sign'))
    include={case for case,s in expected}
    if mode=='validation':
        include={'base','V_base','u284','u8A1','zero','Q8','Q-8','D8','D-8',
                 'no_rq','no_rd','no_qd','combined1','combined2','combined3','combined4'}
    elif mode=='quick':
        include={'base','u284','V_base','combined1','zero'}
    elif mode!='full' or len(include)!=57:
        raise ValueError('expected full, validation, or quick')
    run=json.loads((root/'run.json').read_text())
    if (run['fingerprint']!=fingerprint() or run['cases']!=len(include) or
            run['trajectories']!=len(include)*280):
        raise ValueError('version or count mismatch')
    if run['admission']!=json.loads((REF/'run.json').read_text())['admission']:
        raise ValueError('admission has changed')
    measured=_index(root/'ranks.csv',('case','sign'))
    values=_index(root/'weights.csv',('case','sign','word'))
    saved=_index(reference/'weights.csv',('case','sign','word'))
    if set(measured)!={(case,s) for case in include for s in ('1','-1')}:
        raise ValueError('case/sign mismatch')
    if set(values)!={(case,s,w) for case,s in measured for w in WORDS}:
        raise ValueError('word mismatch')
    for (case,s),row in measured.items():
        _compare(row,expected[case,s])
        if not (0<=float(row['error'])<EPS):
            raise ArithmeticError('replay error')
        site=int(case[4:]) if case.startswith('site') else {
            'combined1':3,'combined2':6,'combined3':4,'combined4':7}.get(case,1)
        groups=[[],[]]
        for w in WORDS:
            item=values[case,s,w]
            _compare(item,saved[case,s,w])
            field=lambda k:float(item[k])
            terms=[field(k) for k in ('via_D','via_Q','read')]
            weights=[field('W'+a) for a in ('10','15','58','63')]
            if not all(-EPS<=v<=1+EPS for v in weights):
                raise ArithmeticError('invalid weight')
            a,b,c,d=weights
            i=field('I')
            if not (abs(math.fsum(terms)-i)<EPS and abs(math.fsum((d,-b,-c,a))-i)<EPS):
                raise ArithmeticError('inconsistent attribution')
            groups[int(str(site) in w)].append((i,field('I221')))
        for col,prefix in enumerate(('','ref_')):
            diff=[x[col]-y[col] for x in groups[0] for y in groups[1]]
            pos=sum(z>EPS for z in diff)
            neg=sum(z< -EPS for z in diff)
            status=('empty_above' if pos==300 else 'occupied_above' if neg==300
                    else 'overlap' if pos and neg else 'ties')
            if (len(diff)!=300 or pos!=int(row[prefix+'pairs']) or neg!=int(row[prefix+'inverse'])
                    or row[prefix+'status']!=status or abs(min(diff)-float(row[prefix+'gap']))>EPS
                    or abs(-max(diff)-float(row[prefix+'reverse']))>EPS):
                raise ArithmeticError((case,s,prefix))
    print(len(include),'conditions,',len(values)*4,'weights OK')


class Reference(unittest.TestCase):
    def test_tables(self):
        validate(REF,'full')


if __name__=='__main__':
    validate(Path(sys.argv[1]),sys.argv[2])
