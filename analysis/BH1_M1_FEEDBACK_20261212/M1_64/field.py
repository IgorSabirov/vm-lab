from pathlib import Path
import subprocess as sp,numpy as np,sys,json,time,concurrent.futures as cf
root=Path(__file__).resolve().parent
o=Path(sys.argv[1]).resolve();o.mkdir()
header=(root/'original/meter.cpp').read_text().split('int main(')[0]
header='double window=0;\n'+header.replace('v=z*m.q;', 'v=z*m.q-window;')
s=(root/'original/drive.cpp').read_text().split('#undef main')[1]
s=s.replace('argc!=6','argc!=8').replace('T=4.04','T=atof(argv[7])').replace('ceil(2.15/h)','ceil(atof(argv[6])/h)')
s=s.replace('bool replace_after=atoi(argv[5]);','double shift=atof(argv[5]);window=shift;').replace('ofstream ts(tag','ofstream ts(tag')
s=s.replace('ofstream ts(path+".events"),signal(path+".incident");','ofstream ts(path+".events"),signal(path+".incident",ios::binary);signal.write((char*)&h,sizeof(h));')
s=s.replace('int jmin=max(1,j0-n-1);','int jmin=max(1,j0-n-1);c[0]=b[1];')
start=s.index('    if(tick==6){')
s=s[:start]+'''    window=0;
'''+s[s.index('   }\n   x=y;',start):]
s=s.replace('if(tick>=6)signal<<wave<<"\\n";','signal.write((char*)&wave,sizeof(wave));')
(o/'wave.cpp').write_text(header+s)
sp.run(['g++','-O3','-std=c++17','-fno-math-errno','-ffp-contract=off',str(o/'wave.cpp'),'-o',str(o/'wave')],check=True)
D=5.123994043826306e-6
def calc(args):
 n,c,extra,depth,w,tt=args
 name=f'{n}{c}{extra}'; st=time.monotonic()
 cmd=['./wave',name,str(n),str(.45 if c=='C' else 0),str(D if c=='C' else 0),str(w),str(depth),str(tt)]
 sp.run(cmd,cwd=o,check=True)
 if not w:
  e=abs(np.loadtxt(o/(name+'.events'))-np.loadtxt(root/f'original/{n}{c}.events')).max()
  assert e<1e-11,e
 print(name,round(time.monotonic()-st,2),flush=True)
 return (cmd,time.monotonic()-st)
jobs=[(n,c,'',7.4,0,41.) for n in (8192,4096,2048,1024) for c in 'AC']
jobs+=[(2048,c,'deep',21.,0,41.) for c in 'AC']
jobs+=[(2048,c,b,7.4,s,41.) for c in 'AC' for b,s in [('plus',1e-5),('minus',-1e-5)]]
with cf.ThreadPoolExecutor(4) as pool:record=list(pool.map(calc,jobs))
(o/'runs.json').write_text(json.dumps(record))
(o/'wave').unlink()
