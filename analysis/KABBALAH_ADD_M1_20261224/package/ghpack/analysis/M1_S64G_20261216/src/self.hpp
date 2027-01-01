// Second-order Taylor expansion of finite-cell gravity in node displacements.
// Exact non-periodic sums of the Taylor coefficients on the FCC difference lattice.
// With d=r_i-r_j, H=Jac(d/|d|^3), T=grad H. No pair softening.
#include <complex>
using Zc=complex<double>;
extern "C" {
 using Plan=void*;
 Plan fftw_plan_dft_r2c_3d(int,int,int,double*,Zc*,unsigned);
 Plan fftw_plan_dft_c2r_3d(int,int,int,Zc*,double*,unsigned);
 void fftw_execute_dft_r2c(Plan,double*,Zc*);
 void fftw_execute_dft_c2r(Plan,Zc*,double*);
 void fftw_destroy_plan(Plan);
}
struct Self {
 static constexpr int L=132,Z=32,R=L*L*Z,F=L*L*(Z/2+1);
 static int loc(int x,int y,int z){return (((x+L)%L)*L+(y+L)%L)*Z+(((z-x-y)/2+4*Z)%Z);}
 static int ab(int a,int b){if(a>b)swap(a,b);return (a? (a==2?5:2+b):b);}
 static int abc(int a,int b,int c){
   if(a>b)swap(a,b);
   if(b>c)swap(b,c);
   if(a>b)swap(a,b);
   return a==0?ab(b,c):a==2?9:5+ab(b,c)-2;
 }
 vector<int> idx;
 Vec ker,local,dyn,back;
 vector<Zc> spec;
 Plan fw,bw; int nr;
 int last=-1,used=0;
 Vec past[4];
 void forward(int i,const double* src){
   Vec v(R);
   for(int j=0;j<nr;j++)v[idx[j]]=src[j];
   fftw_execute_dft_r2c(fw,v.data(),spec.data()+i*F);
 }
 void inverse(int i,double* dst){
   Vec v(R);
   fftw_execute_dft_c2r(bw,spec.data()+i*F,v.data());
   for(int j=0;j<nr;j++)dst[j]=v[idx[j]]/R;
 }
 Self(Model&mod):idx(mod.nr),ker(16*F),local(16*mod.nr),dyn(18*mod.nr),back(18*mod.nr),spec(18*F),nr(mod.nr){
   for(auto &z:past)z.resize(2*D);
   Vec v(R);
   fw=fftw_plan_dft_r2c_3d(L,L,Z,v.data(),spec.data(),64);
   bw=fftw_plan_dft_c2r_3d(L,L,Z,spec.data(),v.data(),64);
   for(int i=0;i<nr;i++)idx[i]=loc(lround(mod.pos[i]*40),lround(mod.pos[nr+i]*40),lround(mod.pos[2*nr+i]*40));
   // Inverse mapping uses signed x,y and z modulo 64. No physical
   // source-target pair has |x|, |y| > 64 or |z| > 31.
   forward(17,mod.pos.data()+3*nr);
   #pragma omp parallel for
   for(int k=0;k<16;k++){
    Vec f(R);
    for(int x=-64;x<=64;x++)for(int y=-64;y<=64;y++)for(int z=-31;z<=31;z++){
     if(((x+y+z)&1) || !(x||y||z))continue;
     double d[]={x*.025,y*.025,z*.025};
     double r2=.025*.025*(x*x+y*y+z*z),r3=1/(r2*sqrt(r2)),r5=r3/r2;
     int s=loc(x,y,z);
     for(int a=0;a<3;a++)for(int b=a;b<3;b++){
      if(k==ab(a,b))f[s]=(a==b)*r3-3*r5*d[a]*d[b];
      for(int c=b;c<3;c++)if(k==6+abc(a,b,c))
       f[s]=r5*(15*d[a]*d[b]*d[c]/r2-3*((a==b)*d[c]+(a==c)*d[b]+(b==c)*d[a]));
     }
    }
    Zc* ptr=spec.data()+F*k;
    fftw_execute_dft_r2c(fw,f.data(),ptr);
    for(int j=0;j<F;j++){
     ker[k*F+j]=k<6?ptr[j].real():ptr[j].imag();
     ptr[j]*=spec[17*F+j];
    }
    inverse(k,local.data()+nr*k);
   }
 }
 ~Self(){fftw_destroy_plan(fw);fftw_destroy_plan(bw);}
 void calc(Model&mod,const double*u,Vec&out){
   const double* w=mod.pos.data()+3*nr;
   // Sources A, V=S-A, A*A, and (A+V)*(A+V)-A*A, mass-weighted.
   #pragma omp parallel for
   for(int j=0;j<nr;j++){
    int i=mod.ix[j];
    double a[3],v[3];
    for(int k=0;k<3;k++){
     a[k]=u[i+k*M];v[k]=u[i+k*M+D]+u[i+k*M+2*D];
     dyn[k*nr+j]=w[j]*a[k];dyn[(k+3)*nr+j]=w[j]*v[k];
    }
    for(int k=0;k<3;k++)for(int b=k;b<3;b++){
     double c=w[j]*(k==b?.5:1);
     dyn[(6+ab(k,b))*nr+j]=c*a[k]*a[b];
     dyn[(12+ab(k,b))*nr+j]=c*(v[k]*a[b]+a[k]*v[b]+v[k]*v[b]);
    }
   }
   #pragma omp parallel for
   for(int i=0;i<18;i++)forward(i,dyn.data()+i*nr);
   // Output C_i=-H_ij*u_j + T_ijk*(u_j u_k/2); B_ij=T_ijk*u_k.
   // T has zero real part in reciprocal space, H has zero imaginary part.
   #pragma omp parallel for
   for(int j=0;j<F;j++){
    Zc s[18],o[18]={};double k[16];
    for(int r=0;r<18;r++)s[r]=spec[r*F+j];
    for(int r=0;r<16;r++)k[r]=ker[r*F+j];
    for(int a=0;a<3;a++)for(int b=0;b<3;b++){
     o[a]-=k[ab(a,b)]*s[b];o[a+3]-=k[ab(a,b)]*s[b+3];
     for(int c=b;c<3;c++){
      Zc t(0,k[6+abc(a,b,c)]);
      int p=6+ab(b,c);
      o[a]+=t*s[p];o[a+3]+=t*s[p+6];
      o[p]+=t*s[a];o[p+6]+=t*s[a+3];
     }
    }
    for(int r=0;r<18;r++)spec[r*F+j]=o[r];
   }
   #pragma omp parallel for
   for(int i=0;i<18;i++)inverse(i,back.data()+i*nr);
   #pragma omp parallel for
   for(int j=0;j<nr;j++){
    int i=mod.ix[j];double a[3],v[3];
    for(int b=0;b<3;b++){a[b]=u[i+b*M];v[b]=u[i+b*M+D]+u[i+b*M+2*D];}
    for(int b=0;b<3;b++){
     double x=back[b*nr+j],y=back[(b+3)*nr+j];
     for(int c=0;c<3;c++){
      int p=ab(b,c);
      double h=local[p*nr+j]-back[(6+p)*nr+j],dh=-back[(12+p)*nr+j];
      x+=h*a[c];y+=h*v[c]+dh*(a[c]+v[c]);
      for(int d=c;d<3;d++){
       double t=local[(6+abc(b,c,d))*nr+j];
       x+=t*dyn[(6+ab(c,d))*nr+j]/w[j];
       y+=t*dyn[(12+ab(c,d))*nr+j]/w[j];
      }
     }
     dyn[b*nr+j]=-mod.g*w[j]*x;dyn[(b+3)*nr+j]=-mod.g*w[j]*y;
    }
   }
   for(int i=0;i<6;i++){
    copy_n(dyn.data()+nr*i,M,out.data()+M*i);
    for(int j=M;j<nr;j++)out[i*M+mod.ix[j]]+=dyn[i*nr+j];
   }
 }
 void apply(Model&mod,const double*u,double*fa,double*fd,double t){
   int it=lround(t/mod.dt),stride=mod.cut;
   if(t<0)it=0;
   if(it%stride==0 && it!=last){
    for(int k=3;k>0;k--)past[k].swap(past[k-1]);
    calc(mod,u,past[0]);
    used=min(used+1,4);last=it;
   }
   if(!used)return;
   double s=double(it-last)/stride,c[4]={};
   for(int l=0;l<used;l++){
    c[l]=1;for(int j=0;j<used;j++)if(l!=j)c[l]*=(s+j)/(j-l);
   }
   #pragma omp parallel for simd
   for(int j=0;j<D;j++){
    double x=0,y=0;
    for(int l=0;l<4;l++){x+=c[l]*past[l][j];y+=c[l]*past[l][j+D];}
    fa[j]+=x;fd[j]+=y;
   }
 }
};
static void self(Model&mod,const double*u,double*fa,double*fd,double t){
 static Self s(mod);
 s.apply(mod,u,fa,fd,t);
}
