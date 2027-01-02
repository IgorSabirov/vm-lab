"""Regression tests for the unified interface, signs, inference and intervention."""
from contextlib import closing
import json
import unittest
from .study import record, analyse
from .geometry import admission, events
from .joint import Joint
from .readout import lengths
from .identity import experiment_id, fingerprint
import hybrid906


class Studies(unittest.TestCase):
    def test_door(self):
        for low,a,b in (('228',None,None),('308',2,2),('813',8,8),('328',2,14)):
            row=admission('221',low)
            self.assertEqual((row['first_plus'],row['first_minus']),(a,b))
            self.assertEqual(row['locked'],a is None)
        self.assertIsNone(admission('221','813',limit=1)['locked'])
        self.assertTrue(admission('221','813',mask=255)['locked'])

    def test_trace_balances(self):
        for upper,low in [('221','813'),('221','308'),('3C0','000'),('1284','0000')]:
            for s in (-1,1):
                with closing(Joint(upper=upper,lower=low,radius=1)) as obj:
                    n=len(upper)
                    for _ in range(8 if low=='813' else 3):
                        if s==1:
                            ev=events(obj.R,s)
                        obj.tick(s)
                        if s==-1:
                            ev=events(obj.R,s)
                        new=sum(k*p for k,p in lengths(obj.R).items())
                        predicted=ev['split_3']+ev['split_C']-ev['merge_12']-ev['merge_84']
                        self.assertAlmostEqual(new-n,predicted,delta=1e-10)
                        n=new

    def test_record_replay(self):
        x=record(dict(upper='221',lower='813'),words=('135','246'))
        y=analyse(json.loads(json.dumps(x)))
        self.assertEqual(y['rays']['-1']['ranks']['I']['status'],'empty_above')
        self.assertEqual(y['rays']['1']['ranks']['I']['status'],'occupied_above')
        self.assertAlmostEqual(y['minus_plus']['246'],.00317634841921377,delta=1e-12)
        for v in y['rays'].values():
            self.assertLess(v['error'],1e-12)
        with self.assertRaises(ValueError):
            analyse(x,reader='111')
        with self.assertRaises(ValueError):
            analyse(dict(x,runs=x['runs'][:-1]))
        x['runs'][0]['ticks'][0]['theta']+=.1
        with self.assertRaises(ValueError):
            analyse(x)

    def test_external_reader(self):
        params=dict(upper='284',lower='813',k_qd=0.,site=2,radius=1)
        x=record(params,steps=4,words=('123','456'),q_wait=-3,d_wait=1)
        y=analyse(x,reader='221')
        for ray in y['rays'].values():
            self.assertEqual(ray['ranks']['I']['ties'],1)
        self.assertEqual(len(x['runs']),16)
        with self.assertRaises(ValueError):
            record(dict(params,word='123'))

    def test_fingerprint(self):
        self.assertEqual(hybrid906.fingerprint(),fingerprint())
        self.assertNotEqual(experiment_id(dict(k_qd=0)),experiment_id(dict(k_qd=.5)))
        self.assertEqual(experiment_id(dict(k=.5,site=2)),experiment_id(dict(site=2,k=.5)))
