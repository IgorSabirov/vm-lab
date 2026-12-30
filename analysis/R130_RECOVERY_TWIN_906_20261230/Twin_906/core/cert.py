from common import *
W=systems()
assert [word(x)for x in W]==[X,Y,'2550004010051005','2550001010054005']
dd.run([('candidate','G',word(z),s) for z in W for s in (1,-1)],str(out/'affine.csv'))
assert (out/'affine.csv').read_bytes()==Path('notes/original.csv').read_bytes()
for r in csv.DictReader(open(out/'affine.csv')):
 assert r['mode']=='root' and int(r['d'])==int(r['g'])*int(r['h'])
