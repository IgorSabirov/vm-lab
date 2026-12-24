#include "self.hpp"
// Direct mutual force from all 21 masses, including moving axes. Differencing
// inverse cubes by factoring the difference of squares avoids subtracting
// a pair of totals. The direction is from a grid point to a mass.
void Model::forces(const double* u,const Ang& q,double t){
 const double *d=u+2*D,*U=u+D;
 double *fa=field.data(),*fd=fa+P;
 const int n=nr;
 double x[21],y[21],z[21],my[21],mz[21],mass[21],fy[21]={},fz[21]={},dy[21]={},dz[21]={};
 constexpr double arm3[]={0.,.027,-.025},mass3[]={.13,.0086,.019};
 bool read=!(cut<0 && t>=18.5);
 double gate=read?1.:0.;
 for(int i=0;i<21;i++){
  int j=i/3,p=port(j);
  double b=arm3[i%3];mass[i]=mass3[i%3];
  Pair s=sine(q[j].q),c=cosine(q[j].q);
  x[i]=.025*(4*j-12);y[i]=u[p]+b*s.a;z[i]=-.1-b*c.a;
  my[i]=d[p]+b*s.d;mz[i]=-b*c.d;
 }
 // Duplicate boundary nodes are folded after the parallel reduction.
 static Vec partial;
 if(partial.size()!=size_t(6*n))partial.resize(6*n);
 double *buf=partial.data();
 const double *X=pos.data(),*Y=X+n,*Z=Y+n,*W=Z+n;
 #pragma omp parallel for reduction(+:fy[:21],fz[:21],dy[:21],dz[:21])
 for(int j=0;j<n;j+=128){
  int len=min(128,n-j);
  alignas(64) double a[128],b[128],c[128],s[128],v[128],r[128],f[6][128]={};
  for(int l=0;l<len;l++){
   int k=ix[j+l];
   a[l]=X[j+l]+u[k];b[l]=Y[j+l]+u[k+M];c[l]=Z[j+l]+u[k+2*M];
   s[l]=d[k]+gate*U[k];v[l]=d[k+M]+gate*U[k+M];r[l]=d[k+2*M]+gate*U[k+2*M];
  }
  for(int i=0;i<21;i++){
   double ay=0,az=0,by=0,bz=0;
   #pragma omp simd reduction(+:ay,az,by,bz)
   for(int l=0;l<len;l++){
    double A=x[i]-a[l],B=y[i]-b[l],C=z[i]-c[l],da=-s[l],db=my[i]-v[l],dc=mz[i]-r[l];
    double r2=A*A+B*B+C*C,dr=da*(2*A+da)+db*(2*B+db)+dc*(2*C+dc);
    double r1=1./sqrt(r2),r3=1./sqrt(r2+dr);
    double fac=g*mass[i]*W[j+l],alpha=fac*r1*r1*r1,beta=fac*r3*r3*r3;
    double delta=-fac*dr*(r1*r3)*(r1*r3)*(r1*r1+r1*r3+r3*r3)/(r1+r3);
    double dfy=B*delta+db*beta,dfz=C*delta+dc*beta;
    f[0][l]+=A*alpha;f[1][l]+=B*alpha;f[2][l]+=C*alpha;
    f[3][l]+=A*delta+da*beta;f[4][l]+=dfy;f[5][l]+=dfz;
    ay-=B*alpha;az-=C*alpha;by-=dfy;bz-=dfz;
   }
   fy[i]+=ay;fz[i]+=az;dy[i]+=by;dz[i]+=bz;
  }
  for(int k=0;k<6;k++)copy(f[k],f[k]+len,buf+j+k*n);
 }
 #pragma omp parallel for simd
 for(int i=0;i<D;i++){
  fa[i]=base[i]+buf[i%M+(i/M)*n];fd[i]=buf[i%M+(i/M+3)*n];
 }
 for(int j=M;j<n;j++)for(int k=0;k<3;k++){
  fa[ix[j]+M*k]+=buf[j+k*n];fd[ix[j]+M*k]+=buf[j+(k+3)*n];
 }
 if(cut>0 && read)self(*this,u,fa,fd,t);
 for(int i=0;i<21;i++){
  for(int j=0;j<i;j++){
   double A=x[i]-x[j],B=y[i]-y[j],C=z[i]-z[j],db=my[i]-my[j],dc=mz[i]-mz[j];
   double r2=A*A+B*B+C*C,dr=db*(2*B+db)+dc*(2*C+dc);
   double r1=1/sqrt(r2),r3=1/sqrt(r2+dr),f=g*mass[i]*mass[j];
   double a=f*r1*r1*r1,b=f*r3*r3*r3,dd=-f*dr*(r1*r3)*(r1*r3)*(r1*r1+r1*r3+r3*r3)/(r1+r3);
   fy[i]-=B*a;fz[i]-=C*a;fy[j]+=B*a;fz[j]+=C*a;
   dy[i]-=B*dd+db*b;dz[i]-=C*dd+dc*b;dy[j]+=B*dd+db*b;dz[j]+=C*dd+dc*b;
  }
 }
 for(int j=0;j<7;j++){
  Pair s=sine(q[j].q),c=cosine(q[j].q),tau{};
  for(int i=3*j;i<3*j+3;i++){
   fa[port(j)]+=fy[i];fd[port(j)]+=dy[i];
   tau=tau+arm3[i%3]*(c*Pair{fy[i],dy[i]}+s*Pair{fz[i],dz[i]});
  }
  fa[D+j]=tau.a;fd[D+j]=tau.d;
 }
}
