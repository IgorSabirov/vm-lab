// Standalone local order, graphs and reverse differentiation for LJfast.
#include "LJfast/md.cpp"
#include <array>
#include <cstdio>
struct Node{
 int mask,first,m;
 int other[11],rem[11];
};
static vector<Node> nodes;
static bool seen[4096];
static void pairs(int mask){
  if(seen[mask]||!mask)return;
  seen[mask]=true;
  Node t={};t.mask=mask;
  int i=t.first=__builtin_ctz(mask);
  for(int p=mask^(1<<i);p;p&=p-1){
    int j=__builtin_ctz(p),k=t.m++;
    t.other[k]=j;t.rem[k]=mask^(1<<i)^(1<<j);
    pairs(t.rem[k]);
  }
  nodes.push_back(t);
}
extern "C" void centro(int m,const double* u,double*val,int* mates,double* gap){
  pairs(4095);
  for(int s=0;s<m;++s,u+=36,mates+=12){
    double W[12][12],d[4096],alt[4096];int arg[4096];
    d[0]=0.;alt[0]=1e90;double z=0.;
    for(int i=0;i<12;++i){
      for(int a=0;a<3;++a)z+=u[3*i+a]*u[3*i+a];
      for(int j=i+1;j<12;++j){
        W[i][j]=0;
        for(int a=0;a<3;++a){double q=u[3*i+a]+u[3*j+a];W[i][j]+=q*q;}
      }
    }
    for(const auto& t:nodes){
      double best=1.e80,next=1.e80;int pos=-1;
      for(int k=0;k<t.m;++k){
        double w=W[t.first][t.other[k]],a=w+d[t.rem[k]],b=w+alt[t.rem[k]];
        if(a<best){next=min(best,b);best=a;pos=k;}
        else next=min(next,a);
      }
      d[t.mask]=best;arg[t.mask]=t.other[pos];alt[t.mask]=next;
    }
    val[s]=d[4095]*12/z; gap[s]=(alt[4095]-d[4095])*12/z;
    for(int p=4095;p;){int i=__builtin_ctz(p),j=arg[p];mates[i]=j;mates[j]=i;p^=(1<<i)^(1<<j);}
  }
}
struct Track: LJ {
  Track(int n):LJ(n){}
  bool load(const double *X,bool first){
    double m=0;
    for(int i=0;i<n;++i){
      x[i]=X[3*i];y[i]=X[3*i+1];z[i]=X[3*i+2];
      if(!first){
        double a=x[i]-px[i],b=y[i]-py[i],d=z[i]-pz[i];m=max(m,a*a+b*b+d*d);
      }
    }
    if(first||m>=.2499999*skin*skin){make_list();return true;}return false;
  }
};
// Return number of static hops; first-arrival time allows only one edge per step.
extern "C" int network(int n,int m,const double*X,const int*G,int*R){
 Track q(n);vector<vector<pair<int,double>>> adj(n);
 vector<int> dist(n),queue(n),reached(n,-1),arrive(n,-1);
 for(int j=0;j<3;++j)reached[G[j]]=0;
 for(int s=0;s<m;++s,X+=3*n){
   if(q.load(X,s==0)){
     for(auto&v:adj)v.clear();
     for(int i=0;i<n;++i)for(int k=q.offset[i];k<q.offset[i+1];k++){
       int j=q.neigh[k];adj[j].emplace_back(i,0.);adj[i].emplace_back(j,0.);
     }
   }
   if(s>0&&s<=12){
     arrive=reached;
     for(int i=0;i<n;++i)if(reached[i]>=0){
       for(auto& it:adj[i]){int j=it.first;
         if(reached[j]>=0)continue;
         double a=X[3*i]-X[3*j],b=X[3*i+1]-X[3*j+1],d=X[3*i+2]-X[3*j+2];
         if(a*a+b*b+d*d<c*c)arrive[j]=s;
       }
     }
     reached=arrive;
   }
   for(int k=0;k<2;k++){
     double r=k?1.35:c;
     fill(dist.begin(),dist.end(),-1);int b=0,e=0;
     for(int j=0;j<3;++j){int i=G[j];dist[i]=0;queue[e++]=i;}
     int done=0;
     while(b<e&&done<3){
       int i=queue[b++];
       for(const auto &it:adj[i]){
         int j=it.first;if(dist[j]>=0)continue;
         double a=X[3*i]-X[3*j],f=X[3*i+1]-X[3*j+1],d=X[3*i+2]-X[3*j+2];
         if(a*a+f*f+d*d>=r*r)continue;
         dist[j]=dist[i]+1;queue[e++]=j;
         done+=int(j==G[3]||j==G[4]||j==G[5]);
       }
     }
     for(int j=0;j<3;j++)R[s*9+3*k+j]=dist[G[3+j]];
   }
   for(int j=0;j<3;j++)R[s*9+6+j]=reached[G[3+j]];
 }
 return 0;
}
constexpr double dt=.002;
inline void add_hess(double *u, const double *w, int i,int j,
                     double a,double b,double d,double g,double h,bool joint){
  auto dir=[&](int i,int j,bool link,bool opp){
    double X=w[i]-(link?w[j]:0.),Y=w[i+1]-(link?w[j+1]:0.),Z=w[i+2]-(link?w[j+2]:0.);
    double f=(a*X+b*Y+d*Z)*h;
    X=X*g+a*f;Y=Y*g+b*f;Z=Z*g+d*f;
    u[i]+=X;u[i+1]+=Y;u[i+2]+=Z;
    if(opp){u[j]-=X;u[j+1]-=Y;u[j+2]-=Z;}
  };
  dir(i,j,joint,joint);if(!joint)dir(j,i,false,false);
}
extern "C" int reverse_lj(int n,int M,int A,int B,const double* X,const double*th,const int*mask,double*P,double*V,const int*take,double*out,double*test){
  Track q(n);const int n3=3*n;int written=0;
  vector<double>w(n3);test[0]=1e9;test[1]=0.;
  auto hess=[&](double scale){
    for(int i=0;i<n;++i)for(int j0=q.offset[i];j0<q.offset[i+1];++j0){
      int j=q.neigh[j0];double x=q.x[i]-q.x[j],y=q.y[i]-q.y[j],z=q.z[i]-q.z[j];
      double r2=x*x+y*y+z*z;test[0]=min(test[0],abs(r2-c*c)); if(r2>=c*c)continue;
      double t=1./r2,l=t*t*t,s=q.shift/sqrt(r2);
      double g=(24*l*(2*l-1)*t+s)*scale;
      double h=(24*l*(8-28*l)*t-s)*t*scale;
      for(int m=0;m<M;++m)add_hess(P+n3*m,V+n3*m,3*i,3*j,x,y,z,g,h,m!=2||mask[i]==mask[j]);
    }
  };
  for(int i=B-1;i>=A;--i){
    for(int u=0;u<M*n3;++u)V[u]+=dt*P[u];
    if(take[i]){
      memcpy(out+written*M*n3,V,sizeof(double)*M*n3);++written;
    }
    if(i==A)break;
    q.load(X+n3*i,i==B-1);
    if(i%120!=0)hess(dt);
    else{
      hess(dt*.5);q.eval<false>();
      const double* row=th+7*(i/120-1);
      double factor=row[1],alpha=i/120<=75?.62:.6,target=row[3];
      for(int u=0;u<n3;++u)w[u]=(X[i*n3+u]-X[(i-1)*n3+u])/dt;
      q.kick(w.data(),dt*.5);
      double mu[3]={},mv[3]={};
      for(int u=0;u<n3;++u){mu[u%3]+=w[u];mv[u%3]+=V[u];}
      for(int k=0;k<3;++k){mu[k]/=n;mv[k]/=n;}
      double norm=0,dot=0;
      for(int u=0;u<n3;++u){w[u]-=mu[u%3];norm+=w[u]*w[u];dot+=w[u]*V[u];}
      double T=norm/(n3-3);
      test[1]=max(test[1],abs(T-row[2]));
      double s=-alpha*target/T/factor*dot/norm;
      for(int u=0;u<n3;++u)V[u]=factor*V[u]+(1-factor)*mv[u%3]+s*w[u];
      for(int u=n3;u<M*n3;++u)V[u]*=factor;
      hess(dt*.5);
    }
  }
  return written;
}
// Forward map used for central differences. Order is the same as the baseline between block boundaries.
extern "C" int forward_lj(int n,int A,int B,double*X,double*V,const double*th,int frozen){
  Track q(n);q.load(X,true);q.eval<true>();
  for(int s=A+1;s<=B;++s){
    q.kick(V,dt*.5);if(!q.drift(V,dt))return 1;
    if(s%120==0)q.eval<true>();else q.eval<false>();
    q.kick(V,dt*.5);
    if(s%120==0){
      const double*row=th+7*(s/120-1);double alpha=s/120<=75?.62:.6;
      double mean[3]={};for(int u=0;u<3*n;++u)mean[u%3]+=V[u];for(double&w:mean)w/=n;
      double norm=0;for(int u=0;u<3*n;++u){double a=V[u]-mean[u%3];norm+=a*a;}
      double factor=frozen?row[1]:sqrt(1+alpha*(row[3]*(3*n-3)/norm-1));
      for(int u=0;u<3*n;++u)V[u]=mean[u%3]+factor*(V[u]-mean[u%3]);
    }
  }
  for(int i=0;i<n;++i){X[3*i]=q.x[i];X[3*i+1]=q.y[i];X[3*i+2]=q.z[i];}return 0;
}
