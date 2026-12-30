// No MD library. Periodic force-shifted LJ; equal masses and reduced units.
#include <algorithm>
#include <cmath>
#include <vector>
using namespace std;
namespace {
constexpr int N=256, D=3*N;
constexpr double rc=2.3;
inline double image(double y,double box){return y-box*nearbyint(y/box);}
inline double force(double r){
 double inv=1/r,b=inv*inv,t=b*b*b;
 return 24*inv*t*(2*t-1);
}
struct pairid {int a,b;};
struct verlet {
 double box,ref[D],a[D],fcut=force(rc);
 vector<pairid> list;
 verlet(double L):box(L){}
 bool rebuild(const double *x){
  if(list.empty())return true;
  for(int i=0;i<D;i+=3){
   double r2=0;
   for(int j=i;j<i+3;++j)r2+=(x[j]-ref[j])*(x[j]-ref[j]);
   if(r2>=.12*.12)return true;
  }
  return false;
 }
 void accel(const double *x){
  if(rebuild(x)){
   copy(x,x+D,ref);
   list.clear();
   for(int i=0;i<D;i+=3)for(int j=0;j<i;j+=3){
    double r2=0;
    for(int k=0;k<3;k++){double z=image(x[i+k]-x[j+k],box);r2+=z*z;}
    if(r2<2.55*2.55)list.push_back({i,j});
   }
  }
  fill(a,a+D,0.);
  for(auto edge:list){
   int i=edge.a,j=edge.b;
   double d[3],r2=0;
   for(int k=0;k<3;k++){d[k]=image(x[i+k]-x[j+k],box);r2+=d[k]*d[k];}
   if(r2>=rc*rc)continue;
   double r=sqrt(r2),m=(force(r)-fcut)/r;
   for(int k=0;k<3;k++){double p=d[k]*m;a[i+k]+=p;a[j+k]-=p;}
  }
 }
};
}
extern "C" void advance(double *x,double *v,double box,double h,int steps,double *trace){
 verlet sys(box);
 sys.accel(x);
 for(int t=0;t<=steps;t++){
  double rsq=0,prod=0;
  for(int k=0;k<3;k++){
   double u=image(x[168*3+k]-x[171*3+k],box);
   rsq+=u*u;prod+=u*(v[168*3+k]-v[171*3+k]);
  }
  *trace++=sqrt(rsq);*trace++=prod/sqrt(rsq);
  if(t==steps)break;
  for(int i=0;i<D;i++){v[i]+=.5*h*sys.a[i];x[i]+=h*v[i];}
  sys.accel(x);
  for(int i=0;i<D;i++)v[i]+=.5*h*sys.a[i];
 }
}
