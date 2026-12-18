from model import r
from pathlib import Path
import csv,random,sys
base=Path(__file__).resolve().parents[1]
root=Path(sys.argv[1]);out=root/'long';out.mkdir(exist_ok=True)
with (out/'seeds.txt').open('w') as f:
    for block in ['main128A','main128D','main1024A','main1024D','r131','extra73','extra257']:
        if not block.startswith('extra'):
            cases=(base/'design'/f'{block}.txt').read_text().splitlines()
        else:
            n=int(block[5:]);gen=random.Random(161217+n)
            w=''.join(str(gen.randrange(4)) for _ in range(n))
            cases=[block+' A '+w+' 0 1']
        for line in cases:
            idx,k,w,T,_=line.split()
            if k not in 'AD':continue
            x=r.named(tuple(map(int,w)))
            if k=='D':x=r.interact(x)
            i=0
            while r.nf(r.word(x)):
                x=r.forward(x);i+=1
            z=''.join(map(str,r.word(x)))
            print(idx,k,w,i,z,file=f)
            with (out/(idx+'.overlap')).open('w') as g:
                if int(T):
                    for a in csv.DictReader((root/'run'/block/'frames.csv').open()):
                        if a['case']==idx and int(a['ray'])==(1 if k=='A' else -1) and int(a['t'])>=i:
                            assert a['merge']=='0'
                            print(a['t'],a['n'],a['split'],a['bits_hash'],file=g)
