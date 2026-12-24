// C-order x,y,z(parity compressed). Three separate displacement components, then seven angles.
#include <cmath>
#include <algorithm>
#include <cstring>
#include <vector>
#include <omp.h>
using namespace std;
const int M=65536,D=3*M,P=D+7;
const double arm=.0086*.027-.019*.025,J=.0086*.027*.027+.019*.025*.025,load=.1576,m=.12;
const double te=.5661983847500274*.24/(2*M_PI), Ke=m/(2*te*te);
inline int port(int j){return M+4096*j;}
struct Block{int n[12];};
static Block blocks[4096];
extern "C" void init(int nth){
 omp_set_num_threads(nth);
 for(int j=0;j<4096;++j) {
  int x=j/64,y=j%64,p=(x+y)%2;
  auto at=[=](int a,int b,int c){return ((x+a+64)%64*64+(y+b+64)%64)*16+(c==0?0:(c>0?p:p-1));};
  blocks[j]={at(1,1,0),at(-1,-1,0),at(1,-1,0),at(-1,1,0),
             at(1,0,1),at(-1,0,-1),at(1,0,-1),at(-1,0,1),
             at(0,1,1),at(0,-1,-1),at(0,1,-1),at(0,-1,1)};
 }
}
// endpoints which would leave the slab are handled separately
inline void site(double* __restrict__ a,const double* __restrict__ q,int j,int k,int omit){
 const int *n=blocks[j].n;
 int i=j*16+k;
 double x=q[i],y=q[i+M],z=q[i+2*M];
 double xy=0,ax=0,xz=0,bx=0,yz=0,cy=0;
 for(int t=0;t<4;t++){
  int r=n[t]+k; double s=t<2?1.:-1.;
  double v=q[r]-x+s*(q[r+M]-y);xy+=v;ax+=s*v;
 }
 for(int t=0;t<4;t++){
  if(omit && ((t==0||t==3)?1:-1)==omit)continue;
  int r=n[t+4]+k,r2=n[t+8]+k;double s=t<2?1.:-1.;
  double v=q[r]-x+s*(q[r+2*M]-z);xz+=v;bx+=s*v;
  double w=q[r2+M]-y+s*(q[r2+2*M]-z);yz+=w;cy+=s*w;
 }
 a[i]=Ke*(xy+xz);a[M+i]=Ke*(ax+yz);a[2*M+i]=Ke*(bx+cy);
}
extern "C" void spring(double*a,const double*q){
 #pragma omp parallel for
 for(int j=0;j<4096;j++){
  int p=(j/64+j)%2;
  site(a,q,j,0,p?0:-1);
  #pragma omp simd
  for(int k=1;k<15;k++)site(a,q,j,k,0);
  site(a,q,j,15,p?1:0);
 }
}
// Finite differences, NOT derivatives: (value at G=0, change at finite G).
struct Pair{double a,d;};
inline Pair operator+(Pair x,Pair y){return {x.a+y.a,x.d+y.d};}
inline Pair operator-(Pair x,Pair y){return {x.a-y.a,x.d-y.d};}
inline Pair operator*(Pair x,Pair y){return {x.a*y.a,x.a*y.d+x.d*(y.a+y.d)};}
inline Pair operator*(double u,Pair x){return {u*x.a,u*x.d};}
inline Pair operator/(Pair x,Pair y){double v=x.a/y.a;return {v,(x.d-v*y.d)/(y.a+y.d)};}
inline Pair th(Pair x){double a=tanh(x.a),d=tanh(x.d);return {a,d*(1-a*a)/(1+a*d)};}
inline Pair sine(Pair x){return {sin(x.a),2*sin(.5*x.d)*cos(x.a+.5*x.d)};}
inline Pair cosine(Pair x){return {cos(x.a),-2*sin(.5*x.d)*sin(x.a+.5*x.d)};}
static void local(double* a,const double* q,const double* v,const double* torque,double* rec,int kind,double t){
 // kind=-1 drive record, 0 baseline, 1 forced finite difference
 for(int j=0;j<7;j++){
  int i=port(j);double c=1/(m+load);
  if(kind<0){
   double w=2*M_PI/.4, r=.1*(1-cos(w*t)),rd=.1*w*sin(w*t),rdd=.1*w*w*cos(w*t);
   double f=(t<.4 && j==0)?-arm*(cos(r)*rdd-sin(r)*rd*rd):0.;
   if(kind==-2 && j==0){a[M+2*16]+=f/(2*m);a[M+62*16]-=f/(2*m);f=0;}
   a[i]=(a[i]*m+f)*c;a[D+j]=0.;continue;
  }
  if(kind==0) {rec[3*j]=q[D+j];rec[3*j+1]=v[D+j];rec[3*j+2]=a[i]*m;}
  Pair Q{rec[3*j],kind?q[D+j]:0},V{rec[3*j+1],kind?v[D+j]:0},F{rec[3*j+2],kind?m*a[i]:0};
  Pair S=sine(Q),h=arm*cosine(Q),z=th(20.*V);
  Pair win=th(20.*(Q*z)+Pair{3.84,0})-th(20.*(Q*z)-Pair{5.46,0});
  double r=j<3?1.006:(j==3?1.:.994);
  Pair tau=(arm*9.81*r*r)*S-2.4e-6*V+2.255e-5*(z*win)+Pair{0,torque[j]};
  Pair acc=c*(F+arm*S*V*V);
  Pair qdd=(tau-h*acc)/(Pair{J,0}-c*h*h);
  Pair ydd=acc-c*h*qdd;
  a[D+j]=kind?qdd.d:qdd.a;a[i]=kind?ydd.d:ydd.a;
 }
}
// Lagrange forcing over a moving stencil on the uniform coarse time grid
extern "C" int solve(int kind,int n,const double* times,int ns,const int* snap,double* Q,double* V,double* hist,double* states,
                     const double* field,int order,double* tr,double* peak) {
 vector<double> mem(6*P);double *x=mem.data(),*v=x+P,*a=v+P,*b=a+P,*c=b+P,*d=c+P;
 int sn=0;
 for(int it=0;it<=n;it++){
  if(sn<ns && it==snap[sn]){memcpy(states+P*sn,Q,P*sizeof(double));sn++;}
  for(int j=0;j<7;j++) {tr[it*14+j]=Q[D+j];tr[it*14+7+j]=V[D+j];}
  if(it==n)break;
  double h=times[it+1]-times[it];double *stages[]={a,b,c,d};
  for(int l=0;l<4;l++){
   double time=times[it]+(l==0?0:l==3?h:.5*h);
   if(kind<0 && l==3 && fabs(time-.4)<1.e-11)time=.4-1.e-14;
   if(kind<0 && l==0 && fabs(time-.4)<1.e-11)time=.4+1.e-14;
   const double *q=l?x:Q,*vel=l?v:V;double* acc=stages[l];
   double wt[32]={},tau[7]={};int k=0,nw=0;
   if(kind==1){
    double r=time*(ns-1)/times[n]; k=max(0,min(ns-order,int(floor(r))-(order-1)/2));nw=order;
    if(fabs(r-round(r))<1.e-9){k=round(r);nw=1;wt[0]=1;}
    else for(int j=0;j<nw;j++) {wt[j]=1;for(int b1=0;b1<nw;b1++)if(j!=b1)wt[j]*=(r-k-b1)/(j-b1);}
    for(int j=0;j<7;j++)for(int u=0;u<nw;u++)tau[j]+=wt[u]*field[(k+u)*P+D+j];
   }
   spring(acc,q);
   #pragma omp parallel for schedule(static)
   for(int block=0;block<D;block+=512){
    double buf[512]={};
    for(int u=0;u<nw;u++){
     const double* f=field+(k+u)*P+block;
     #pragma omp simd
     for(int z=0;z<512;z++)buf[z]+=wt[u]*f[z];
    }
    #pragma omp simd
    for(int z=0;z<512;z++)acc[block+z]=(acc[block+z]+buf[z])/m;
   }
   local(acc,q,vel,tau,hist+(it*4+l)*21,kind,time);
   if(l<3){
    double hh=l==2?h:h*.5;
    #pragma omp parallel for simd
    for(int i=0;i<P;i++){
     x[i]=Q[i]+hh*vel[i];v[i]=V[i]+hh*acc[i];
    }
   }
  }
  #pragma omp parallel for simd
  for(int i=0;i<P;i++){
   Q[i]+=h*(V[i]+(h/6)*(a[i]+b[i]+c[i]));
   V[i]+=(h/6)*(a[i]+2*b[i]+2*c[i]+d[i]);
  }
 }
 return sn;
}
