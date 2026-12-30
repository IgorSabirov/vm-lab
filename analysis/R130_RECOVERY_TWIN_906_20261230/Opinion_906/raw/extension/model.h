// Independent tagged G on 3 positions of each species. Sorted supports with a marked A at 0.
#include <bits/stdc++.h>
using namespace std;
struct State{
  // port 0=absent, else 4*tag+colour
  struct V{int a,b; bool operator==(const V&z)const{return a==z.a&&b==z.b;}};
  int n=0;V x[520];
  static int c(int a){return a&3;}
  static char hex(V v){int a=c(v.a),b=c(v.b);return "0123456789ABCDEF"[(a&1)+2*(a&2)+2*(b&1)+4*(b&2)];}
  string word() const{string w;for(int i=0;i<n;i++)w+=hex(x[i]);return w;}
  bool same(const State&z)const{
    if(n!=z.n)return false;
    for(int i=0;i<n;i++)if(x[i].a==z.x[0].a){
        for(int j=0;j<n;j++)if(!(x[(i+j)%n]==z.x[j]))return false;
        return true;
    }return false;
  }
  static int nxt(int a,bool meet,int s){
    if(!a)return 0;
    int q=c(a);return a-q+(meet?1+(q+(s<0))%3:(q==3?3:3-q));
  }
  void mix(int s){
    int t=x[s<0?n-1:0].a;
    if(s<0)for(int i=n-1;i>=0;i--)x[i].a=i?x[i-1].a:t;
    else for(int i=0;i<n;i++)x[i].a=i+1<n?x[i+1].a:t;
  }
  void local(int s){for(int i=0;i<n;i++){V&t=x[i];bool h=t.a&&t.b;t={nxt(t.a,h,s),nxt(t.b,h,s)};}}
  static int link(V u,V v){
    if(c(u.a)==1&&!u.b&&!v.a&&c(v.b)==1)return 1;
    if(!u.a&&c(u.b)==2&&c(v.a)==2&&!v.b)return 2;
    return 0;
  }
  struct Log{int relay=0,e=0,t=0,n=0,y=0,both=0;int coded[5]={};};
  Log step(int s){
    if(s<0){local(s);mix(s);}
    int k=link(x[n-1],x[0])?n-1:0;
    V v[520];int m=0;Log r;
    for(int i=0;i<n;i++){
      V u=x[k];k++;if(k==n)k=0;
      int l=link(u,x[k]);if(l){u.a+=x[k].a;u.b+=x[k].b;++i;k++;if(k==n)k=0;}
      int a=c(u.a),b=c(u.b);
      if(a&&b){
         if(a==1&&b==3)r.relay|=1; if(a==3&&b==1)r.relay|=2;
         if((a&2)&&(b&1)) r.y|=1<<(u.a>>2);
         if((a&1)&&(b&2)) r.both|=1<<(u.a>>2);
         int bit=1<<((u.a>>2)*3+(u.b>>2)); if(!l)r.t|=bit;
         if(l?l==(s==1?2:1):!(a==b&&a==(s==1?2:1))){r.e|=bit;
           int shift=(u.a>>2)*2, hi=a>>1,hb=b>>1;
           r.coded[0]|=(1+hi-hb)<<shift;
           r.coded[1]|=(1+hb-hi)<<shift;
           r.coded[2]|=(hi+hb)<<shift;
           r.coded[3]|=(hi+2*hb)<<shift;
           r.coded[4]|=(1+hi+hb)<<shift;}
      }
      if(!l&&a==b&&(a==1||a==2)){
          v[m+(a==2)]={u.a,0};v[m+(a==1)]={0,u.b};m+=2;
      }else v[m++]=u;
    }
    assert(m+4<520);n=m;copy(v,v+n,x);if(s>0){mix(s);local(s);}
    r.n=n;return r;
  }
};
