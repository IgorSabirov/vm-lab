"""Small real Git repositories, with no network or publication."""
import csv
import json
import io
import subprocess
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from inventory import Trees, scan, VM, REGISTRY, TABLE, pages
from register import render


class TestRegister(unittest.TestCase):
    def setUp(self):
        self.p=Path(self.enterContext(tempfile.TemporaryDirectory()))
        self.git('init','-q','-b','main')
        self.git('config','user.email','tests@example.invalid')
        self.git('config','user.name','tests')
        self.g=Trees(self.p)
        self.g.prefetch=lambda ids: None

    def git(self,*args):
        return subprocess.check_output(['git',*args],cwd=self.p).decode().strip()

    def commit(self, files):
        for name,body in files.items():
            f=self.p/name
            if body is None:
                f.unlink()
            else:
                f.parent.mkdir(parents=True,exist_ok=True)
                f.write_text(body,encoding='utf-8')
        self.git('add','.')
        self.git('commit','-qm','sample')
        return self.git('rev-parse','HEAD')

    def test_registration(self):
        reg=json.dumps(dict(results=[dict(id='R1',sources=['analysis/old/file'])]))
        self.commit({REGISTRY:reg,'analysis/old/file':'a','analysis/past/app':'b'})
        main=self.commit({'analysis/past/app':None,'analysis/old2/new':'c',
                          'results/VM_WORKSPACE_SNAPSHOTS/code':'copy'})
        one=self.commit({'analysis/new/README.md':'Hello','analysis/new/pkg906/r':'1'})
        two=self.commit({'analysis/new/a':'2','analysis/old/more':'a'})
        pulls={n:dict(sha=s,state='open',title='[PR](url) | text') for n,s in [(1,one),(2,two)]}
        def go():
            return scan(VM,self.g,{'main':main,'topic':two},{1:one,2:two},pulls)
        data,source=go()
        outputs=render(data,source)
        self.assertEqual(outputs,render(*go()))
        records={r['path']:r for r in data['works']}
        self.assertNotIn('results/VM_WORKSPACE_SNAPSHOTS',records)
        self.assertEqual(records['analysis/new']['components'],['pkg906'])
        self.assertEqual(records['analysis/new']['prs'],[2,1])
        self.assertEqual(records['analysis/new']['state'],'open')
        self.assertEqual(records['analysis/past']['state'],'history')
        self.assertEqual(records['analysis/old']['state'],'main')
        self.assertEqual(records['analysis/old']['direct_R'],['R1'])
        self.assertFalse(records['analysis/old2']['direct_R'])
        self.assertEqual(len(list(csv.DictReader(io.StringIO(outputs['WORKS.csv'].decode())))),len(records))
        later,_=scan(VM,self.g,{'main':main},{},{},data)
        old={r['path']:r for r in later['works']}
        self.assertEqual(old['analysis/new']['state'],'archived')
        updated,_=scan(VM,self.g,{'main':two},{},{},later)
        self.assertEqual(sum(r['path']=='analysis/new' for r in updated['works']),1)
        self.assertEqual(next(r['state'] for r in updated['works'] if r['path']=='analysis/new'),'main')
        pulls[2]['sha']=one
        with self.assertRaises(ValueError):
            go()

    def test_runs(self):
        repo='IgorSabirov/ToV'
        base=self.commit({TABLE:'../results/RUN-1a/stdout.txt',
            'experiments/EXP-1/protocol.json':'{}','experiments/EXP-2/PLAN.md':'plan',
            'results/RUN-1/manifest.json':json.dumps(dict(run_id='RUN-1',experiment_id='EXP-1',status='passed')),
            'closure/donor_readmes/X/a':'donor','closure/candidates/Z.md':'draft'})
        tip=self.commit({'research/lab.md':'note'})
        data,src=scan(repo,self.g,{'main':base,'other':tip},{},{})
        render(data,src)
        self.assertEqual(data['summary']['coverage'],dict(experiments=2,protocols=1,manifests=1,
                                                       unlisted_runs=1,without_run=1))
        self.assertEqual(data['summary']['states'],dict(main=4,branch=1))

    def test_unusual_roots(self):
        sha=self.commit({'E.md':'review','05_MATTER.md':'collection','unknown/new':'data',
                         'tools/not_work.py':'','WORKS.md':'','donor_readmes/tools/sample':'',
                         'results/VM_WORKSPACE_SNAPSHOTS/copy/file':'', 'README.md':''})
        self.assertEqual({k:v[0] for k,v in self.g.discover(sha).items()},
                         {'E.md':'document','05_MATTER.md':'document','unknown':'candidate',
                          'donor_readmes':'source_bundle'})

    def test_pagination(self):
        p=[dict(number=i,head={'sha':str(i).zfill(40)},state='open',merged_at=None,title='',
                draft=False,base={'ref':'topic'}) for i in range(101)]
        with patch('inventory.batches',return_value=[p[:100],p[100:]]):
            self.assertEqual(len(pages(VM)),101)
        with patch('inventory.batches',return_value=[p[:100],p[:1]]):
            with self.assertRaises(ValueError):
                pages(VM)


if __name__=='__main__':
    unittest.main()
