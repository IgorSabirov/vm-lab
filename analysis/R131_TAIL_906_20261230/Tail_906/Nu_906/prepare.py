"""Build a local R131 extension. All frozen files remain untouched."""
from pathlib import Path
import subprocess,shutil,os,sys
ROOT=Path(__file__).resolve().parent
work=Path(sys.argv[1]).resolve()
shutil.copytree(ROOT/'rates/ref/echo/base',work)
os.chdir(work)
subprocess.run(['sh','build.sh'],check=True)
source=Path('profile.cpp').read_text()
def ch(a,b):
    global source
    assert source.count(a)==1,a
    source=source.replace(a,b)
ch("struct Run{",'''
static double heat=1.,*Z=nullptr,*sp=nullptr;
static int sz=0,nx=0,method=0,recorded=0;
extern "C" void setup(double g,int mode,int n,double* spl,int cap,double* data){
 heat=g;method=mode;nx=n;sp=spl;sz=cap;Z=data;recorded=0;
}
extern "C" int used(){return recorded;}
static double adj(double x,int col,double def){
 if(!sp)return def;
 int i=clamp(int(x*(nx-1)/xend),0,nx-2);
 double v=x-i*(xend/(nx-1));auto a=sp+12*i+4*col;
 return exp(((a[0]*v+a[1])*v+a[2])*v+a[3])*def;
}
static const double weakmult=1.;
static const bool active=false;
static const int reaction=0;
static const double power=1.;
struct Run{''')
ch('double Q=T*T*T*T*T*','double Q=heat*T*T*T*T*T*')
ch('  if(!nuc)return out;','''  if(sp){
    out.weaknp=adj(x,0,method>=2?dt:out.weaknp);
    out.weakpn=adj(x,1,method>=2?dt:out.weakpn);
  }
  if(!nuc)return out;''')
ch('  int j=clamp(int(upper_bound(rgrid','''  if(sp)rho=adj(x,2,rho);
  int j=clamp(int(upper_bound(rgrid''')
rad=(ROOT/'rates/radau.hpp').read_text().replace('    if(nuc){','''    if(sp)for(int b=0;b<2;b++)K[j][0][b]=adj(X,b,method>=2?scale:K[j][0][b]);
    if(nuc){''',1).replace('       for(int k=0;k<12;k++){','''       if(sp)density=adj(X,2,density);
       for(int k=0;k<12;k++){''')
assert rad.count('adj(')==2
ch(' int compute(double *out){',rad+'\n int compute(double *out){')
ch('  if(!thermal())return -3;', '''  if(!thermal())return -3;
  if(Z){
   if(grid.size()>(size_t)sz)return -9;
   auto saved=save();
   for(size_t i=0;i<grid.size();i++){
     auto s=history[i];dr=s.r;remaining=s.left;started=s.on;
     auto b=back[i];double x=grid[i];auto d=rhs(x,b);
     double* a=Z+10*i;
     a[0]=x;a[1]=b.a;a[2]=b.z;a[3]=b.t;a[4]=d.a;a[5]=d.z;a[6]=d.t;
     a[7]=sector(x,b.a)/gg;a[8]=atend-b.a;a[9]=3.*.875*exp(4*b.z);
   }
   dr=saved.r;remaining=saved.left;started=saved.on;
   recorded=grid.size();
   if(method<0){
     for(int k=0;k<16;k++)out[k]=0;
     out[1]=1;out[9]=neff;out[10]=0;out[11]=back.back().t;out[12]=jump;out[13]=mis;
     return 0;
   }
  }''')
ch('   V d[3],s=y;','''   if(method%2==1){if(!radau_step(y,x,h,l,r,dl,dr,nuc))return -6;}else{
   V d[3],s=y;''')
ch('   y=s;\n   double mass=', '   y=s;}\n   double mass=')
Path("nu.cpp").write_text(source)
subprocess.run('g++ -O3 -std=c++17 -shared -Wall -fPIC nu.cpp -o nu.so'.split(),check=True)
