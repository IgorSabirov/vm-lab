"""Generate separate diagnostic libraries from the unchanged archived R131 source."""
from pathlib import Path
import sys,subprocess
source=Path('profile.cpp').read_text()
def change(old,new):
    global source
    assert source.count(old)==1,old
    source=source.replace(old,new)
rad='radau' in sys.argv
change('struct Run{','''
static int variant=0, reaction=0;
static double low=0.,high=0.,power=0.,weakmult=1.;
static bool active=false;
extern "C" void design(int scheme,int k,double lo,double hi,double norm,double W){
    variant=scheme;reaction=k;low=lo;high=hi;power=norm;weakmult=W;
}
static double *tr=nullptr;
static int space=0,used=0;
extern "C" void background(double *target,int cap){tr=target;space=cap;used=0;}
extern "C" int usedrows(){return used;}
struct Run{''')
change('  vector<double> edges={0.,xend};','''  vector<double> edges={0.,xend};
  for(double T:{low,high}) if(T>T1*1000 && T<T0*1000)edges.push_back(log(T0*1000/T));''')
change('  if(!nuc)return out;','''  out.weaknp*=weakmult; out.weakpn*=weakmult;
  if(!nuc)return out;''')
change('            *(rx[k][3]<0?1.:rho)*(rx[k][2]==rx[k][3]?.5:1.);','''            *(rx[k][3]<0?1.:rho)*(rx[k][2]==rx[k][3]?.5:1.);
   if(active && k==reaction)out.rr[k]*=power;''')
change('  if(!thermal())return -3;','''  if(!thermal())return -3;
  if(variant==-1){
    for(int i=0;i<16;i++)out[i]=0;
    out[1]=1;out[9]=neff;out[11]=back.back().t;out[12]=jump;out[13]=mis;out[14]=birth?1000*T0*exp(-xs):0;return 0;
  }''')
change('   V d[3],s=y;','''   double mid=1000*T0*exp(-x-0.5*h);
   active=mid>low && mid<high;
   if(tr){
     if(used>=space)return -8;
     double *z=tr+12*used++;
     z[0]=x; z[1]=grid[i]; z[2]=l.t; z[3]=r.t; z[4]=l.a; z[5]=r.a;
     z[6]=dl.t;z[7]=dr.t;z[8]=dl.a;z[9]=dr.a;z[10]=atend;z[11]=nuc;
   }
   V d[3],s=y;''')
if rad:
    change(' int compute(double *out){',Path('../../../radau.hpp').read_text()+'\n int compute(double *out){')
    change('   V d[3],s=y;', '''   if(variant==1){
       if(!radau_step(y,x,h,l,r,dl,dr,nuc))return -6;
   }else{
   V d[3],s=y;''')
    change('   y=s;\n   double mass=', '   y=s;}\n   double mass=')
name='rada' if rad else 'joint'
Path(name+'.cpp').write_text(source)
subprocess.run(['g++','-O3','-Wall','-std=c++17','-fPIC','-shared',name+'.cpp','-o',name+'.so'],check=True)
