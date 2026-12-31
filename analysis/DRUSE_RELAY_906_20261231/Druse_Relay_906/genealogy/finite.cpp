// Reuse only pair evaluation, given a fixed schedule for all neighbour lists.
#include "LJfast/md.cpp"
extern "C" int branch(int n,int stride,int first,int last,const double*X,const double*V,
  const double*th,const int*save,double*dst,double*margin){
  LJ q(n);vector<double>v(V,V+3*n);double mu[3]={};
  const double dt=.002;
  for(int j=0;j<n;++j){
    q.x[j]=X[3*j];q.y[j]=X[3*j+1];q.z[j]=X[3*j+2];
    for(int k=0;k<3;++k)mu[k]+=V[3*j+k];
  }
  // Reference centre of mass is at rest to roundoff. Use exactly the same zero for all branches.
  for(int k=0;k<3;++k)if(abs(mu[k]/n)>1e-10)return -2;
  q.make_list();q.eval<true>();int count=0;double maxd=0;
  for(int i=first+1;i<=last;++i){
    q.kick(v.data(),dt*.5);
    for(int j=0;j<n;++j){
      q.x[j]+=dt*v[3*j];q.y[j]+=dt*v[3*j+1];q.z[j]+=dt*v[3*j+2];
      double a=q.x[j]-q.px[j],b=q.y[j]-q.py[j],d=q.z[j]-q.pz[j],w=a*a+b*b+d*d;
      if(!isfinite(w)||w>=.2499999*skin*skin)return -1;
      maxd=max(maxd,w);
    }
    if((i-first)%stride==0)q.make_list();
    if(i%120==0)q.eval<true>();else q.eval<false>();
    q.kick(v.data(),dt*.5);
    if(i%120==0){double factor=th[7*(i/120-1)+1];for(double &w:v)w*=factor;}
    if(save[i]){
      ++count; for(int j=0;j<n;++j){*dst++=q.x[j];*dst++=q.y[j];*dst++=q.z[j];}
    }
  }
  *margin=sqrt(maxd);return count;
}
