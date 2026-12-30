"""Instrument a temporary copy of the actual solver. The original file is immutable."""
from pathlib import Path
import subprocess
s=Path('profile.cpp').read_text()
def insert(key,repl):
    global s
    assert s.count(key)==1,key
    s=s.replace(key,repl)
insert('struct Run{','''
// Column 0 x, 1 T, 2 T9, 3 age, 4 H, 5 dt/dx, 6 rho_b, 7 z,
// 8 and 9 weak, 10..17 Y, 18..29 raw forward, 30..41 reverse,
// 42..53 forward per second with density and symmetry, 54..65 reverse idem,
// 66 step, 67 stage, 68 a_end-a, 69 T_weak, 70 step size h, 71 source H fraction.
constexpr int stride=72;
static double *logptr=nullptr;
static int capacity=0,used=0,swap_mode=0;
static vector<double> refx,refa,refz;
extern "C" void record(double* p,int n){logptr=p;capacity=n;used=0;}
extern "C" int entries(){return used;}
extern "C" void control(int mode,int n,double* x,double* a,double* z){
    swap_mode=mode;
    if(n){refx.assign(x,x+n);refa.assign(a,a+n);refz.assign(z,z+n);}
}
double interp(double x,const vector<double>& vals){
    int j=clamp(int(upper_bound(refx.begin(),refx.end(),x)-refx.begin())-1,0,(int)refx.size()-2);
    return vals[j]+(vals[j+1]-vals[j])*((x-refx[j])/(refx[j+1]-refx[j]));
}
struct Run{''')
insert('  vector<double> edges={0.,xend};', """  vector<double> edges={0.,xend};
  if(swap_mode==4||swap_mode==5)edges.push_back(log(T0*1000/refx[0]));""")
insert('  int i=clamp(int(149*(1-x/xend)),0,148);','''  const double plasma=T;
  if(swap_mode==2)T*=exp(b.z-interp(x,refz));
  if(swap_mode==3)T*=exp(interp(x,refz)-b.z);
  int i=clamp(int(149*(1-x/xend)),0,148);
  if(swap_mode==2||swap_mode==3){
    while(i>0&&T<weak[weakid][i][0])--i;
    while(i<148&&T>weak[weakid][i+1][0])++i;
  }
  double *pout=logptr&&used<capacity?logptr+stride*used:nullptr;
  if(pout){pout[0]=x;pout[1]=plasma;pout[2]=t;pout[3]=b.t;
    BG f=rhs(x,b);pout[4]=f.a/f.t;pout[5]=f.t;pout[7]=b.z;
    pout[68]=atend-b.a;pout[69]=T;
    pout[71]=sector(x,b.a)*pow(H0*plasma*plasma/pout[4],2);
  }''')
insert('  if(!nuc)return out;', '''  if(pout){pout[8]=out.weaknp/dt;pout[9]=out.weakpn/dt;}
  if(!nuc)return out;''')
insert('  int j=clamp(int(upper_bound(rgrid', '''  if(swap_mode==1)rho=rho0*(w/.02242)*exp(3*interp(x,refa))/(4.5425e-8*4.5425e-8*4.5425e-8);
  if(pout)pout[6]=rho;
  int j=clamp(int(upper_bound(rgrid''')
insert('            *(rx[k][3]<0?1.:rho)*(rx[k][2]==rx[k][3]?.5:1.);', '''            *(rx[k][3]<0?1.:rho)*(rx[k][2]==rx[k][3]?.5:1.);
   if(swap_mode==4 && k==0 && plasma*1000<refx[0]*(1.-1e-11))out.rr[k]=0.;
   if(pout){
     pout[18+k]=f/dt;
     pout[30+k]=(f/dt)*abc[0][k]*pow(t,abc[1][k])*exp(abc[2][k]/t);
     pout[42+k]=out.fr[k]/dt;
     pout[54+k]=out.rr[k]/dt;
   }''')
insert('    if(!stage(base,s,p,nuc))return -1;', '''    if(!stage(base,s,p,nuc))return -1;
    if(logptr){
     if(used>=capacity)return -10;
     double *row=logptr+stride*used++;
     for(int k=0;k<8;k++)row[10+k]=s[k];
     row[66]=i;row[67]=j+1;row[70]=h;
    }''')
Path('probe.cpp').write_text(s)
subprocess.run('g++ -Wall -O3 -std=c++17 -fPIC -shared probe.cpp -o probe.so'.split(),check=True)
