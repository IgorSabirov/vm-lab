"""Publish into a real temporary bare Git remote. No GitHub writes here."""
import os
import subprocess
import tempfile
import unittest
from unittest.mock import patch

from inventory import Trees, VM, pages
import work_publish as pub


class Publish(unittest.TestCase):
    def setUp(self):
        self.g=Trees(self.enterContext(tempfile.TemporaryDirectory()))
        self.remote=self.enterContext(tempfile.TemporaryDirectory())
        subprocess.run(['git','init','-q','--bare',self.remote],check=True)
        self.g.git('init','-q','--bare')
        self.g.git('remote','add','origin',self.remote)
        self.g.env['GIT_ALLOW_PROTOCOL']='file'
        self.files={k:b'{}' for k in pub.NAMES}
        self.enterContext(patch.dict(os.environ,GITHUB_REPOSITORY=VM,GITHUB_REF='refs/heads/main',
                                     GITHUB_TOKEN='mock',GITHUB_EVENT_NAME='push'))
        self.send=self.enterContext(patch.object(pub,'send',side_effect=self.local_push))

    def local_push(self,g,repo,sha):
        g.git('push','-q','origin',sha+':'+pub.REF)

    def test_create_noop_refresh(self):
        self.files['WORKS.json']=b'{}'+b' '*1_100_000
        first=pub.publish(self.g,VM,self.files,None)
        self.g.git('fetch','-q','origin',pub.REF+':refs/scanned/heads/work-register')
        self.assertEqual(pub.previous(self.g,VM),(first,{}))
        self.assertEqual(pub.publish(self.g,VM,self.files,first),first)
        self.assertEqual(self.send.call_count,1)
        self.files['README.md']='Обновление'.encode()
        second=pub.publish(self.g,VM,self.files,first)
        self.assertEqual(self.g.git('rev-parse',second+'^').decode().strip(),first)
        self.assertEqual(self.g.git('show',first+':README.md'),b'{}')
        self.assertEqual(pub.branches(self.g),{pub.REF:second})

    def test_wrong_context_or_payload(self):
        for env in ({'GITHUB_EVENT_NAME':'pull_request'},{'GITHUB_REF':'refs/heads/topic'},
                    {'GITHUB_REPOSITORY':'IgorSabirov/ToV'},{'GITHUB_TOKEN':''}):
            with patch.dict(os.environ,env), self.assertRaises(ValueError):
                pub.publish(self.g,VM,self.files,None)
        for files in ({},self.files|{'nested/a':b'x'},self.files|{'WORKS.json':b''}):
            with self.assertRaises(ValueError):
                pub.publish(self.g,VM,files,None)
        self.send.assert_not_called()

    def test_wrong_owner_and_stale_ref(self):
        first=pub.publish(self.g,VM,self.files,None)
        with self.assertRaises(ValueError):
            pub.publish(self.g,VM,self.files,None)
        with self.assertRaises(ValueError):
            pub.manifest(self.g,'IgorSabirov/ToV',first)
        self.assertEqual(self.send.call_count,1)

    def test_intervening_writer(self):
        with patch.object(pub,'branches',side_effect=[{},{pub.REF:'e'*40}]), self.assertRaises(ValueError):
            pub.publish(self.g,VM,self.files,None)
        self.send.assert_not_called()

    def test_pr_pages(self):
        def answer(n,more):
            item=dict(number=n,headRefOid=str(n)*40,title='PR',isDraft=False,baseRefName='main',state='OPEN')
            page=dict(nodes=[item],totalCount=2,pageInfo=dict(hasNextPage=more,endCursor=str(n)))
            return dict(data=dict(repository=dict(pullRequests=page)))
        with patch.object(pub,'response',side_effect=[answer(1,True),answer(2,False)]):
            self.assertEqual(list(pages(VM)),[1,2])
        with patch.object(pub,'response',return_value=answer(1,False)),self.assertRaises(ValueError):
            pages(VM)


if __name__=='__main__':
    unittest.main()
