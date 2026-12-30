// R131 external DR series. SDIRK3 Alexander on log(T_start/T), aligned knots.
// Diagnostic variant: identical integration knots for all linear forward tables.
static const double *rgrid, *forward_table;
static int ngrid;
extern "C" void configure(int m, double *u,double *f,double *a,int we);
#include <cmath>
#include <algorithm>
#include <array>
#include <fstream>
#include <vector>
#include <cstdio>
using namespace std;
constexpr double pi=3.141592653589793, gg=pi*pi/15;
constexpr int n=8;
using V=array<double,n>;
struct BG {double a,z,t;}; // ln(a/a_in), ln(Tnu/T), t/s
BG operator+(BG a,BG b){return {a.a+b.a,a.z+b.z,a.t+b.t};}
BG operator*(double c,BG a){return {c*a.a,c*a.z,c*a.t};}
double rho0,T0,T1,H0,xend,cf[4096][5],knots[60],rates[12][60],abc[3][12],weak[1][150][3],unc[12][60];
int rx[12][4];
V initialY;
template<class T> void getdata(ifstream &f,T &a){f>>a;}
template<class T,size_t N> void getdata(ifstream &f,T (&a)[N]){for(auto &b:a)getdata(f,b);}
extern "C" int init(){
 ifstream f("inputs.dat");
 f>>rho0>>T0>>T1>>H0;
 for(auto &a:initialY) f>>a;
 getdata(f,cf);getdata(f,rx);getdata(f,knots);getdata(f,rates);
 getdata(f,abc);getdata(f,weak);getdata(f,unc);
 xend=log(T0/T1); return f.good();
}
int weakidx;
extern "C" void configure(int m, double *u, double *f, double *a,int we){
 ngrid=m; rgrid=u; forward_table=f; weakidx=we;
 for(int j=0;j<3;j++)for(int k=0;k<12;k++)abc[j][k]=a[j*12+k];
}
// Additional option: finite BH1 reservoir in units of the photon density at its start.
double birth=0;
extern "C" void setbirth(double t){birth=t;}
struct Run{
 double w,atend=0,neff=0,maxerr=0;
 int count; double *times,*weights,*energies;
 double dr=0,remaining=0,total=0,rc=0,xs=0,as=0,jump=0,mis=0;
 bool started=false;
 struct State{double r,left;bool on;};
 vector<State> history;
 State save()const{return {dr,remaining,started};}
 double sector(double x, double a)const{
   if(!birth)return dr*gg*exp(4*(x-a));
   const double u=a-as;
   return gg*exp(4*(x-xs))*(started ?
       exp(-4*u)*(rc+dr+remaining*exp(u)):
       ((rc+0.75*total)*exp(-4*u)+.25*total));
 }
 int res,weakid;
 vector<double> grid;
 vector<BG> back;
 Run(double om,int q,int m,double* tau,double* amps,double* temp):
  w(om),count(m),times(tau),weights(amps),energies(temp),res(q),weakid(weakidx){}
 BG rhs(double x,BG b){
  double u=x*(4095/xend); int j=clamp((int)u,1,4093); u-=j;
  double c[5];
  for(int i=0;i<5;i++)
   c[i]=cf[j-1][i]*(-u*(u-1)*(u-2)/6)+cf[j][i]*((u+1)*(u-1)*(u-2)/2)
       +cf[j+1][i]*(-(u+1)*u*(u-2)/2)+cf[j+2][i]*((u+1)*u*(u-1)/6);
  double T=T0*exp(-x),z=b.z,r4=exp(4*z),rn=7*pi*pi/40*r4;
  double rd=sector(x,b.a);
  double H=H0*T*T*sqrt(c[0]+rn+rd);
  double Q=T*T*T*T*T*(-c[3]*expm1(9*z)-c[4]*r4*expm1(z));
  double dt=c[2]/(3*H*c[1]+Q);
  return {H*dt,1+dt*(-H+Q/(4*rn)),dt};
 }
 BG step(double l,double h, BG b){
  BG a=rhs(l,b),c=rhs(l+h/2,b+(h/2)*a),d=rhs(l+h/2,b+(h/2)*c),e=rhs(l+h,b+h*d);
  return b+(h/6)*(a+2*c+2*d+e);
 }
 // Solve for both ln(a*/a0) and ln(T0/T*) at prescribed age. No temperature input.
 bool shoot(const vector<double>& edges){
   if(!birth)return true;
   for(int i=0;i<count;i++) total+=weights[i];
   remaining=total;rc=.75*.2928/1.175*total;
   xs=as=0.5*log(birth/(pow(1.5/T0*pow(10.75,-.25),2)));
   if(times[0]!=birth)return false;
   for(int k=0;k<30;k++){
     BG b={0,0,pow(1.5/T0*pow(10.75,-.25),2)};
     double l=0;
     for(double x:edges){
       if(x-l<1.e-13)continue;
       BG r=step(l,x-l,b);
       if(r.t<birth){b=r;l=x;continue;}
       double lo=l,hi=x;
       for(int it=0;it<43;it++){
         double y=(lo+hi)/2;
         if(step(l,y-l,b).t<birth)lo=y;else hi=y;
       }
       double y=(lo+hi)/2;
       r=step(l,y-l,b);
       mis=max(abs(xs-y),abs(as-r.a));
       if(mis<2.e-13)return true;
       xs=y;as=r.a;break;
     }
   }
   return false;
 }
 bool thermal(){
  // Align the pulse and all rate knots. A moving pulse splits a fixed mesh.
  vector<double> edges={0.,xend};
  for(int i=0;i<ngrid;i++) if(rgrid[i]*T0/100>T1) edges.push_back(log(100./rgrid[i]));
  for(auto const& v:weak[0])if(v[0]>T1&&v[0]<T0)edges.push_back(log(T0/v[0]));
  // A uniform background mesh keeps stationary nodes when T* changes.
  int N=ceil(xend*res);
  for(int j=1;j<N;j++)edges.push_back(xend*j/N);
  sort(edges.begin(),edges.end());
  if(!shoot(edges))return false;
  BG b={0,0,pow(1.5/T0*pow(10.75,-.25),2)};
  int m=0;
  grid.push_back(0.); back.push_back(b); history.push_back(save());
  if(times[0]<=b.t) return false;
  for(double x:edges){
   double l=grid.back();
   if(x-l<1.e-13)continue;
   BG z=step(l,x-l,b);
   while(m<count && times[m]<=z.t){
    // Invert t(x) on the current thermal interval before injecting energy.
    double lo=l,hi=x;
    for(int k=0;k<43;k++){
     double y=(lo+hi)*.5;
     if(step(l,y-l,b).t<times[m])lo=y;else hi=y;
    }
    double y=(lo+hi)*.5;
    b=step(l,y-l,b); l=y;
    if(abs(b.t-times[m])>2.e-10*(1+times[m]))return false;
    double stamp=times[m];
    do{
     energies[m]=1000*T0*exp(-l);
     if(birth){
       double before=sector(l,b.a);
       started=true;
       dr+=weights[m]*exp(b.a-as);
       remaining-=weights[m];
       if(m+1==count){
         if(abs(remaining)>1.e-13)return false;
         remaining=0;
       }
       jump=max(jump,abs(sector(l,b.a)-before)/gg);
     }else dr+=weights[m]*exp(4*(b.a-l));
     ++m;
    }while(m<count && times[m]==stamp);
    if(l-grid.back()>1.e-13){
     grid.push_back(l); back.push_back(b); history.push_back(save());
    }else history.back()=save();
    z=step(l,x-l,b);
   }
   b=z;
   if(x-grid.back()>1.e-13){grid.push_back(x);back.push_back(b);history.push_back(save());}
  }
  atend=b.a;
  neff=(3*.875*exp(4*b.z)+sector(xend,b.a)/gg)/(.875*pow(4./11,4./3));
  return m==count;
 }
 struct Rates{double weaknp,weakpn,fr[12],rr[12];};
 Rates evaluate(double x,BG b,double dt,bool nuc){
  Rates out={};
  double T=T0*exp(-x),t=100*exp(-x);
  int i=clamp(int(149*(1-x/xend)),0,148);
  auto W=weak[weakid];double u=(T-W[i][0])/(W[i+1][0]-W[i][0]);
  out.weaknp=dt*(W[i][1]+u*(W[i+1][1]-W[i][1]));
  out.weakpn=dt*(W[i][2]+u*(W[i+1][2]-W[i][2]));
  if(!nuc)return out;
  double rho=rho0*(w/.02242)*exp(3*(atend-b.a))/(4.5425e-8*4.5425e-8*4.5425e-8);
  int j=clamp(int(upper_bound(rgrid,rgrid+ngrid,t)-rgrid)-1,0,ngrid-2);
  double p=(t-rgrid[j])/(rgrid[j+1]-rgrid[j]);
  for(int k=0;k<12;k++){
   const double *v=forward_table+k*ngrid;
   double f0=v[j],f1=v[j+1];
   double f=dt*(f0+p*(f1-f0));
   out.fr[k]=f*rho*(rx[k][0]==rx[k][1]?.5:1.);
   out.rr[k]=f*abc[0][k]*pow(t,abc[1][k])*exp(abc[2][k]/t)
            *(rx[k][3]<0?1.:rho)*(rx[k][2]==rx[k][3]?.5:1.);
  }
  return out;
 }
 // Solve y = base + gamma*h*f(x,y). Coefficients include gamma*h*dt/dx.
 bool stage(const V& base,V& y,const Rates& p,bool nuc){
  if(!nuc){
   y=base;y[0]=(base[0]+p.weakpn*(base[0]+base[1]))/(1+p.weaknp+p.weakpn);
   y[1]=base[1]+(base[0]-y[0]);return true;
  }
  for(int it=0;it<12;it++){
   double A[8][9]={};
   for(int i=0;i<n;i++){A[i][i]=1;A[i][n]=base[i]-y[i];}
   double v=p.weaknp*y[0]-p.weakpn*y[1];
   A[0][n]-=v;A[1][n]+=v;
   A[0][0]+=p.weaknp;A[1][0]-=p.weaknp;A[0][1]-=p.weakpn;A[1][1]+=p.weakpn;
   for(int k=0;k<12;k++){
    auto [a,b,c,d]=rx[k];
    double F=p.fr[k],B=p.rr[k],r=F*y[a]*y[b]-B*y[c]*(d>=0?y[d]:1);
    for(int j=0;j<4;j++){
     int m=rx[k][j]; if(m<0)continue;
     double s=j<2?1:-1;
     A[m][n]-=s*r;
     A[m][a]+=s*F*y[b]; A[m][b]+=s*F*y[a];
     A[m][c]-=s*B*(d>=0?y[d]:1);
     if(d>=0)A[m][d]-=s*B*y[c];
    }
   }
   for(int i=0;i<n;i++){
    int q=i;
    for(int l=i+1;l<n;l++)if(abs(A[l][i])>abs(A[q][i]))q=l;
    if(i!=q)for(int j=i;j<=n;j++)swap(A[i][j],A[q][j]);
    double inv=1/A[i][i];
    for(int l=i+1;l<n;l++){
     double mult=A[l][i]*inv;
     for(int j=i+1;j<=n;j++)A[l][j]-=mult*A[i][j];
    }
   }
   double worst=0;
   for(int i=n-1;i>=0;i--){
    for(int j=i+1;j<n;j++)A[i][n]-=A[i][j]*A[j][n];
    double dy=A[i][n]/=A[i][i];
    y[i]+=dy;worst=max(worst,abs(dy)/(abs(y[i])+1e-18));
   }
   if(worst<1e-11)return true;
  }
  return false;
 }
 int compute(double *out){
  if(!thermal())return -3;
  V y=initialY;
  const double g=.4358665215084589994,c[3]={g,(1+g)/2,1},a21=(1-g)/2,
     a31=-(6*g*g-16*g+1)/4,a32=(6*g*g-20*g+5)/4;
  for(size_t i=1;i<grid.size();i++){
   double x=grid[i-1],h=grid[i]-x;
   auto prev=history[i-1]; dr=prev.r; remaining=prev.left; started=prev.on; bool nuc=(x+h/2)>log(10.);
   BG l=back[i-1],r=back[i],dl=rhs(x,l),dr=rhs(grid[i],r);
   V d[3],s=y;
   for(int j=0;j<3;j++){
    double u=c[j];
    BG b=((1+2*u)*(1-u)*(1-u))*l + (u*(1-u)*(1-u)*h)*dl
          + (u*u*(3-2*u))*r + (u*u*(u-1)*h)*dr;
    Rates p=evaluate(x+h*u,b,g*h*rhs(x+h*u,b).t,nuc);
    V base=y;
    for(int m=0;m<n;m++){
     if(j==1)base[m]+=a21*d[0][m];
     if(j==2)base[m]+=a31*d[0][m]+a32*d[1][m];
    }
    if(!stage(base,s,p,nuc))return -1;
    for(int m=0;m<n;m++)d[j][m]=(s[m]-base[m])/g;
   }
   y=s;
   double mass=y[0]+y[1]+2*y[2]+3*(y[3]+y[4])+4*y[5]+7*(y[6]+y[7]);
   maxerr=max(maxerr,abs(mass-1));
  }
  for(int i=0;i<n;i++)out[i]=y[i];
  out[8]=times[0];out[9]=neff;out[10]=maxerr;out[11]=back.back().t;out[12]=jump;out[13]=mis;out[14]=birth?1000*T0*exp(-xs):0;out[15]=birth?rc+dr:0;
  return 0;
 }
};
extern "C" int profile(double w,int q,int m,double* t,double* r,double* keV,double* out){
 if(w<=0||q<400||m<1)return -2;
 for(int j=0;j<m;j++) if(r[j]<0||(j>0&&t[j]<t[j-1]))return -2;
 return Run(w,q,m,t,r,keV).compute(out);
}
