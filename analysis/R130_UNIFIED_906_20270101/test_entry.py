"""Small integration tests via the root facade. Run with python -m unittest."""
import unittest
import hybrid906 as api

class Entry(unittest.TestCase):
    def test_examples(self):
        for lo in ("328","B20"):
            for name in "AB":
                for s in (1,-1):
                    unmarked=list(api.deterministic(api.WORDS[name],lo,s))
                    tagged=list(api.deterministic(api.WORDS[name],lo,s,labels=True))
                    raw=list(api.run(api.WORDS[name],lo,s,mask=1+4+8+16+256))
                    for a,b,c in zip(unmarked,tagged,raw,strict=True):
                        for k in ("length","splits","M","J","U","Bc","Bw","Vhidden"):
                            self.assertEqual(a[k],b[k])
                            self.assertEqual(a[k],c[k])
    def test_names_and_joint_rotation(self):
        for digits in ("12","84","906","00050A05A5A50A","300C21","ABCDEF"):
            word=tuple(int(c,16) for c in digits)
            start=api.named(word)
            for forward,reverse in ((api.step,api.undo),(api.undo,api.step)):
                for use in (True,False):
                    old=start
                    for _ in range(6):old=forward(old,use)
                    for _ in range(6):old=reverse(old,use)
                    self.assertIn(start,[old[i:]+old[:i] for i in range(len(old))])
            z=(word,tuple(i%16 for i in range(len(word))))
            y=api.two_rows(api.two_rows(z,1),-1)
            pair=tuple(zip(*y))
            self.assertIn(tuple(zip(*z)),[pair[j:]+pair[:j] for j in range(len(word))])
    def test_empty(self):
        for s in (1,-1):
            r=list(api.run("000","328",s,steps=2))
            self.assertEqual(r[-1]["length"],3)
            self.assertEqual(r[-1]["writes"],0)
            self.assertEqual(r[-1]["trigger"],0)
    def test_mechanical_loop(self):
        from .probes import probe
        rows=probe(("221","328",1,12))
        self.assertAlmostEqual(rows[23]["P_forward_1to9"],.375)
        self.assertAlmostEqual(rows[-1]["P_forward_1to9"],.5)
    def test_invalid(self):
        for kw in (dict(sign=0),dict(mask=512),dict(lower="0000"),dict(probe=0),
                   dict(omit={0:"R"}),dict(steps=-1),dict(omit={1:"Z"})):
            with self.assertRaises(ValueError):list(api.run("221",**kw))
