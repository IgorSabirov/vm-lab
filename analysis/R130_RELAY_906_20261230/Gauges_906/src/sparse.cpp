// Independent tagged G on 3 positions of each species. Sorted supports with a marked A at 0.
#include <bits/stdc++.h>
using namespace std;
struct State{
  // port 0=absent, else 4*tag+colour
  struct V{int a,b; bool operator==(const V&z)const{return a==z.a&&b==z.b;}};
  int n=0;V x[220];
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
  struct Log{int e=0,t=0,n=0,y=0,both=0;};
  Log step(int s){
    if(s<0){local(s);mix(s);}
    int k=link(x[n-1],x[0])?n-1:0;
    V v[220];int m=0;Log r;
    for(int i=0;i<n;i++){
      V u=x[k];k++;if(k==n)k=0;
      int l=link(u,x[k]);if(l){u.a+=x[k].a;u.b+=x[k].b;++i;k++;if(k==n)k=0;}
      int a=c(u.a),b=c(u.b);
      if(a&&b){
         if((a&2)&&(b&1)) r.y|=1<<(u.a>>2);
         if((a&1)&&(b&2)) r.both|=1<<(u.a>>2);
         int bit=1<<((u.a>>2)*3+(u.b>>2)); if(!l)r.t|=bit;
         if(l?l==(s==1?2:1):!(a==b&&a==(s==1?2:1))){r.e|=bit;}
      }
      if(!l&&a==b&&(a==1||a==2)){
          v[m+(a==2)]={u.a,0};v[m+(a==1)]={0,u.b};m+=2;
      }else v[m++]=u;
    }
    assert(m+4<220);n=m;copy(v,v+n,x);if(s>0){mix(s);local(s);}
    r.n=n;return r;
  }
};
// Shifts in 3 positions are just bit-field packing, no hashing.
const int H=48;
struct Record {string w; int p=0; string a[2];};
int main(){
 ofstream out("out/sparse.csv"),witness("out/samples.csv"),ref("out/control.csv");
 out<<"N,known_positions,mode,starts,classes,singletons,ambiguous,periodic_proved,largest,last_change_within_H\n";
 witness<<"N,known_positions,mode,size,w1,p1,w2,p2\n";
 ref<<"word,plus,minus,period\n";
 for(int n=3;n<=6;n++){
   vector<Record> rows;
   for(int i=1;i<n;i++)for(int j=i+1;j<n;j++)for(int k=0;k<n;k++)for(int l=k+1;l<n;l++)for(int m=l+1;m<n;m++){
     for(int t=0;t<729;t++){
       State z;z.n=n;fill(z.x,z.x+n,State::V{0,0});int v=t;
       auto c=[&](){int r=v%3;v/=3;return r+1;};
       z.x[0].a=c();z.x[i].a=4+c();z.x[j].a=8+c();z.x[k].b=c();z.x[l].b=4+c();z.x[m].b=8+c();
       Record r;r.w=z.word();int h=0;
       for(int s:{1,-1}){
         State x;x.n=n;copy(z.x,z.x+n,x.x);
         for(int u=0;u<H;u++){
           auto a=x.step(s);int y=a.y+8*a.both;
           r.a[h].push_back(y);
           if(s>0&&!r.p&&x.same(z))r.p=u+1;
           if(s<0&&r.p&&u+1==r.p)assert(x.same(z));
         }h++;
       }
       if(n==3||t%113==0||r.w=="D0D0D0"||r.w=="909090"){
        ref<<r.w;for(auto&b:r.a){ref<<",";for(unsigned char a:b)ref<<(a&7);}ref<<","<<r.p<<"\n";
       }
       rows.push_back(move(r));
     }
   }
   for(int known:{1,0})for(string mode:{"Y+","Y-","Y+-","YX+-"}){
     vector<pair<string,int>> v;
     int mask=mode=="YX+-"?63:7;
     for(int j=0;j<(int)rows.size();++j){
       auto&r=rows[j];string key;
       for(int k=0;k<H;k++){
          int a=mode=="Y-"?0:r.a[0][k]&mask,b=mode=="Y+"?0:r.a[1][k]&mask;
          key+=char(a);key+=char(b);
       }v.emplace_back(move(key),j);
     }
     if(known)for(auto it=v.begin();it!=v.end();it+=729)sort(it,it+729);
     else sort(v.begin(),v.end());
     int cl=0,un=0,pp=0,ma=0,last=0,ex=0;
     for(int i=0,j;i<(int)v.size();i=j){
       int end=known?((i/729+1)*729):int(v.size());cl++;
       for(j=i+1;j<end&&v[j].first==v[i].first;j++);
       if(j<end){
         int d=0;while(v[i].first[d]==v[j].first[d])d++;
         last=max(last,d/2+1);
       }
       int g=j-i;ma=max(ma,g);
       if(g==1){un++;continue;}
       bool ok=true;int p=0;
       for(int k=i;k<j;k++){
         int q=rows[v[k].second].p;
         if(!q||(p&&p+q-gcd(p,q)>H))ok=false;
         if(!p)p=q;
       }
       if(ok)pp+=g;
       if(ex++<3||g>=12){
         witness<<n<<","<<known<<","<<mode<<","<<g;
         for(int k=i;k<i+2;k++){auto&r=rows[v[k].second];witness<<","<<r.w<<","<<r.p;}
         witness<<"\n";
       }
     }
     out<<n<<","<<known<<","<<mode<<","<<v.size()<<","<<cl<<","<<un<<","<<v.size()-un<<","<<pp<<","<<ma<<","<<last<<"\n";
     out.flush();
   }
 }
}
