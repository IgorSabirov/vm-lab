"""Distinguish current names, persistent names and externally tagged particles."""
from pathlib import Path
import csv
import json
import unittest
from check import F, child, ring, controls, calculate
from names.probe import probe, rename, expr
from record import follow, read_record

def expand(n):
    if n[0]=='join':
        return ('J',expand(n[1]),expand(n[2]))
    t=('A',n[0])
    for c in n[1]:
        t=('LR'[int(c)],t)
    return t

def trail(w,end,permute=False):
    X=ring(w)
    if permute:
        X=[type(v)((30-3*v.name[0],''),v.a,v.b) for v in X]
    start=X[1].name
    history={}
    for n in range(end+1):
        # Analyst follows the selected path. The tag does not enter read_record.
        v,=[v for v in X if v.a==1]
        t=expand(v.name)
        yield (n,expr(rename(t,{})),expr(rename(t,history)),read_record(start,v.name),v.b)
        X=F(X)

def comparison(end=64):
    aa,bb=[list(trail(w,end)) for w in ['2330','23302330']]
    return [dict(n=a[0],same_single_name=int(a[1]==b[1]),
                 same_prefix=int(all(x[2]==y[2] for x,y in zip(aa[:i+1],bb[:i+1]))),
                 record_base=int(a[3]),record_repeated=int(b[3]),
                 original_b_base=int(a[4]==1),original_b_repeated=int(b[4]==1))
            for i,(a,b) in enumerate(zip(aa,bb))]

class ObservationTests(unittest.TestCase):
    def test_laws(self):
        self.assertEqual(controls(),5460)
    def test_different_series(self):
        records,rows=calculate()
        self.assertEqual(records['rings']['2330']['original_b'][:3],[0,5,16])
        self.assertEqual(records['rings']['23302330']['original_b'][:3],[0,16,56])
        self.assertEqual(records['rings']['2330']['any_b'],records['rings']['23302330']['any_b'])
        self.assertEqual(rows[5]['local_bits'],rows[70]['local_bits'])
        self.assertEqual(rows[5]['local_bits'],'030')
        self.assertEqual((rows[5]['original_pair'],rows[70]['original_pair']),(1,0))
    def test_two_implementations_and_permutations(self):
        for w in ('2330','23302330'):
            history=list(trail(w,127))
            self.assertEqual(history,list(trail(w,127,True)))
            for (n,cur,prefix,match,b),row in zip(history,probe(w,127),strict=True):
                self.assertEqual((n,cur,prefix,b),(row['t'],row['local'],row['prefix_increment'],row['partner_b']))
    def test_no_particle_tags(self):
        for w in ('2330','23302330'):
            path=follow(w)
            for n,single,history,record,b in trail(w,127):
                name,occupied,match=next(path)
                self.assertEqual((expr(rename(expand(name),{})),occupied,match),(single,int(b is not None),record))
    def test_delayed_record(self):
        rows=comparison()
        self.assertTrue(all(r['same_single_name'] for r in rows))
        self.assertEqual(next(r['n'] for r in rows if not r['same_prefix']),10)
        self.assertEqual(next(r['n'] for r in rows if r['record_base']!=r['record_repeated']),10)
        self.assertEqual((rows[10]['record_base'],rows[10]['record_repeated']),(1,0))
        self.assertEqual((rows[10]['original_b_base'],rows[10]['original_b_repeated']),(0,0))
    def test_saved_results(self):
        result,trace=calculate()
        path=Path(__file__).parent/'results'
        saved=json.loads((path/'summary.json').read_text())
        self.assertEqual(saved.pop('control_words'),5460)
        self.assertEqual(result,saved)
        for n,rows in [('trace',trace),('memory',comparison())]:
            with (path/(n+'.csv')).open(newline='') as f:
                self.assertEqual(list(csv.DictReader(f)),[{k:'' if v is None else str(v) for k,v in r.items()} for r in rows])

if __name__=='__main__':
    unittest.main()
