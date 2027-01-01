#include <cmath>
#include <algorithm>
#include <omp.h>
#include <cstdio>
// x[spin, flattened shape-Fock pair, input], last dimension two.
extern "C" void cheb(int d,int nang,int m,int nt,const int* start,const int* spin,const int* edges,const double* F,const int* below,const int* above,const double* sq,const double* n,const double* coeff,double center,double scale,double* x,double* y,double* z,double* out) {
 const long N=70L*d;
 for(int j=0;j<=m;j++){
   double aa=(j==0?1:2)/scale;
   #pragma omp parallel for schedule(dynamic,24)
   for(int sg=0;sg<35*nang;sg++){
     const int s=sg/nang,g=sg%nang;
     int left=start[g],l=start[g+1]-left;
     const int *hop=spin+7*s, *adj=edges+10*sg;
     const double *f=F+3*sg;
     int b=left+s*d;
     for(int k=0;k<l;k++){
       int p=2*(b+k);double r0=y[p],r1=y[p+1];
       for(int t=0;t<nt;t++){
         long o=(2*t+(j&1))*N+p;
         double c=coeff[j*nt+t];
         out[o]+=c*r0;out[o+1]+=c*r1;
       }
       if(j==m)continue;
       double h0=(n[k]-center)*r0,h1=(n[k]-center)*r1;
       for(int t=1;t<=hop[0];t++){int q=2*(hop[t]*d+left+k);h0+=y[q];h1+=y[q+1];}
       for(int t=1;t<=adj[0];t++){int a=adj[t];if(k<start[a+1]-start[a]){int q=2*(s*d+start[a]+k);h0+=.5*y[q];h1+=.5*y[q+1];}}
       for(int t=0;t<3;t++){
         int q=below[3*k+t];
         if(q>=0){double a=sq[3*k+t]*f[t];int e=2*(b+q);h0+=a*y[e];h1+=a*y[e+1];}
         q=above[3*k+t];
         if(q<l){double a=sq[3*q+t]*f[t];int e=2*(b+q);h0+=a*y[e];h1+=a*y[e+1];}
       }
       z[p]=aa*h0-x[p];z[p+1]=aa*h1-x[p+1];
     }
   }
   std::swap(x,y);std::swap(y,z);
 }
}
