// Exhaustive masks, no reduction by rotations. Fail on any unresolved case.
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <string>
#include <algorithm>
#include <iostream>
#include <fstream>
#include <vector>
using namespace std;
using Mask=unsigned char;
using U=uint64_t;
const int LIM=512;
inline bool both(int a){return (a&5)&&(a&10);}
inline int change(int a){return (a>>2)|((a&3)<<2);}
inline int join(int a,int b){return (a==1&&b==2)?3:(a==8&&b==4)?12:0;}
inline int rewrite(Mask* x,int n,Mask* y){
  int phase=join(x[n-1],x[0])?n-1:0;
  int m=0;
  for(int i=0;i<n;i++){
    int k=phase? (i==0?n-1:i-1):i;
    int a=x[k],b=x[k+1==n?0:k+1],j=join(a,b);
    if(j){y[m++]=j;i++;}
    else if(a==3){y[m++]=1;y[m++]=2;}
    else if(a==12){y[m++]=8;y[m++]=4;}
    else y[m++]=a;
  }
  return m;
}
// +/- labels the inverse or forward orientation by the actual implementation.
inline int backward(Mask *x,int n){
  Mask tmp[LIM];
  for(int j=0;j<n;j++){
    if(both(x[j])&&x[j]!=12)return 0;
    tmp[j]=change((x[j]&10)|(x[j?j-1:n-1]&5));
  }
  return rewrite(tmp,n,x);
}
inline bool forward(Mask* x,int& n){
  Mask *tmp;
  Mask cells[LIM];tmp=cells;
  n=rewrite(x,n,tmp);
  for(int j=0;j<n;j++){
    int a=(tmp[j]&10)|(tmp[(j+1)==n?0:j+1]&5);
    if(both(a)&&a!=3)return false;
    x[j]=change(a);
  }
  return true;
}
inline int kind(Mask* x,int n){
  int mask=0;for(int j=0;j<n;j++){mask|=x[j];if(both(x[j]))return 0;}
  int hi=(mask==12),lo=(mask==3);if(!hi&&!lo)return 0;
  int anchor=0;while(!x[anchor])anchor++;
  int prev=anchor;
  for(int q=anchor+1;q<=anchor+n;q++){
    int j=q<n?q:q-n;
    if(!x[j])continue;
    int g=q-prev-1,a=x[prev],b=x[j];
    if(hi){if(g%2)return 0;}
    else if(a==b?g%2:(!(g%2)&&!(a==1&&b==2&&g==0)))return 0;
    prev=j;
  }
  return hi?2:1;
}
int main(int argc,char **argv){
  assert(argc==2);string out=argv[1];
  ofstream summary(out+"/scan.csv"),all(out+"/rays.csv"),hist(out+"/branch.csv");
  summary<<"n,all,mixed,back_high,back_low,back_total,both_fork,forward_max,back_max,first_inverse_candidates\n";
  all<<"n,word,kind,forward_first\n";hist<<"n,sign,first,count\n";
  const char* sym="0123456789ABCDEF";
  for(int n=1;n<=8;n++){
    U back[130]={},front[130]={},K[3]={};Mask w[9],z[LIM];
    int M=0,T=0;
    U R=1ULL<<(4*n),mixed=R-2*(1ULL<<(2*n))+1,eligible=0;
    bool full=n<=6;
    const int inv[8]={0,1,2,4,5,8,10,12};
    for(U index=0; index<(full?R:1ULL<<(3*n)); index++){
      int colors=0;bool ok=true;
      for(int j=0;j<n;j++){
        int m=full?(index>>(4*j))&15:inv[(index>>(3*j))&7];
        colors|=m;w[j]=m;if(both(m)&&m!=12)ok=false;
      }
      if(!both(colors))continue;
      int f=0;
      if(full || kind(w,n)){
        copy_n(w,n,z);int m=n;
        for(int t=1;t<=n*(2*n+1)+2;t++){
          assert(2*m<LIM);
          if(!forward(z,m)){f=t;break;}
        }
        assert(f>0);
        if(full){front[f]++;M=max(M,f);}
      }
      if(!ok){back[1]++;continue;}
      eligible++;
      int k=kind(w,n);K[k]++;
      copy_n(w,n,z);int m=n;
      int h=0;
      for(int t=1;t<=80;t++){
        assert(2*m<LIM);
        m=backward(z,m);
        if(!m){h=t;break;}
        if(k && t%2==(k==1)){
          if(kind(z,m)!=2){cerr<<"closure failure";return 1;}
        }
        if(k&&t==16)break;
      }
      if(bool(k)==bool(h)){
        for(int j=0;j<n;j++)cerr<<sym[w[j]];
        cerr<<" test "<<k<<" fork "<<h<<endl; return 1;
      }
      if(k){
        all<<n<<",";
        for(int j=0;j<n;j++) all<<sym[w[j]];
        all<<","<<(k==1?"L":"H")<<","<<f<<"\n";
      } else {back[h]++;T=max(T,h);}
    }
    if(!full)back[1]=mixed-eligible;
    assert(eligible==(1ULL<<(3*n))-2*(1ULL<<(2*n))+1);
    U a=0,b=0;
    for(int t=1;t<=120;t++){
      if(back[t])hist<<n<<",-1,"<<t<<","<<back[t]<<"\n";
      if(front[t])hist<<n<<",1,"<<t<<","<<front[t]<<"\n";
      a+=front[t]; b+=back[t];
    }
    assert(!full || a==mixed);assert(b+K[1]+K[2]==mixed);
    summary<<n<<","<<R<<","<<mixed<<","<<K[2]<<","<<K[1]<<","<<K[1]+K[2]<<","<<b<<","<<(full?to_string(M):"")<<","<<T<<","<<eligible<<"\n";
    cout<<n<<" "<<K[2]<<" "<<K[1]<<" max "<<M<<" "<<T<<endl;
  }
}
