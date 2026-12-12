from common import *
here=Path(__file__).resolve().parent
text=(here/'midpoint.cpp').read_text().split('extern "C"')[0]
text=text.replace('std::sin','sine').replace('std::cos','cosine').replace('std::tanh','hyper')
text=text.replace('using Real=long double;',(here/'jet_body.hpp').read_text())+(here/'jet_run.hpp').read_text()
dirs=np.array([[1,0,0,0,0,0,0],[0,1,1,1,0,0,0],[0,0,0,0,1,1,1],[0,1,1,-2,0,0,0],[0,0,0,0,1,1,-2]],dtype=float)
dirs[3:]/=np.sqrt(6)
with tempfile.TemporaryDirectory() as td:
    cpp=Path(td)/'taylor.cpp';cpp.write_text(text);so=cpp.with_suffix('.so')
    subprocess.run(['g++','-O3','-std=c++17','-shared','-fPIC','-fopenmp',str(cpp),'-o',str(so)],check=True)
    lib=c.CDLL(str(so))
    lib.jets.argtypes=[np.ctypeslib.ndpointer(np.float64,flags='C_CONTIGUOUS')]*3
    r=np.empty((3,5,24,2,4))
    assert not lib.jets(X[-1],dirs,r)
np.savez_compressed(out/'taylor.npz',points=X[-1],dirs=dirs,series=r)
rows=[]
for k in [0,6,7]:
    J=np.concatenate([read(r[:,:3,...,1],k),read(r[:,3:,...,2],k),-np.sqrt(6)*read(r[:,3:,...,3],k)],axis=1).transpose(0,2,1)
    prev=np.load(out/('invariants'+str(k)+'.npz'))['estimates'][1,-1]
    scale=np.linalg.norm(J[-1],axis=0)
    for n in [3,5,7]:
        z=(J/scale)[...,:n];s=vals(z[-1]);d1=vals(z[0]-z[1])[0];d2=vals(z[1]-z[2])[0]
        rows.append([k or 'Y',n,s[-1],d1,d2,vals(((J[-1]-prev)/scale)[:,:n])[0],int(sum(s>10*max(d1,d2)))])
write('taylor.csv','map columns weakest delta1 delta2 vs_differences rank10',rows)
