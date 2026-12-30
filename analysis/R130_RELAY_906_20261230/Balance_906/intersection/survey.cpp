#include <array>
#include <algorithm>
#include <vector>
#include <map>
#include <set>
#include <iostream>
#include <fstream>
#include <cassert>
#include <cstdint>
#include <string>
using namespace std;
using u=uint32_t;
int m(int a,int b){return (a&1)+2*(a&2)+2*(b&1)+4*(b&2);}
int ca(int x){return ((x&1)+((x&4)>>1));} int cb(int x){return ca(x>>1);}
string word(const vector<int>&w){string k;for(int x:w)k+="0123456789ABCDEF"[x];return k;}
string load(const vector<int>&w){string k(4,'0');for(int x:w)for(int j=0;j<4;j++)k[j]+=bool(x&(1<<j));return k;}
struct Cell{int a,b;};
// carriers tagged by 4+colour. The other colours are 1..3. Vacancy is 0.
int colour(int c,bool other,char law,int d){
 if(!c)return 0;
 if(law=='R')law='G';
 const string ops=other?(string("GSVY")):string("GSX");
 if(ops.find(law)==string::npos)return c;
 if(other&&(law=='G'||law=='V'))return (c&4)|(((c&3)+(d==1?0:1))%3+1);
 return (c&4)|((c&3)==3?3:3-(c&3));
}
void colourQ(vector<Cell>&z,char law,int d){
 int n=z.size();
 if(d==1){int a=z[0].a;for(int j=0;j<n;j++)z[j].a=j+1==n?a:z[j+1].a;}
 for(auto&x:z){x.a=colour(x.a,x.b,law,d);x.b=colour(x.b,x.a,law,d);}
 if(d==-1){int a=z[n-1].a;for(int j=n-1;j>=0;j--)z[j].a=j==0?a:z[j-1].a;}
}
int merge(Cell x,Cell y){
 if((x.a&3)==1&&!x.b&&!y.a&&(y.b&3)==1)return 1;
 if(!x.a&&(x.b&3)==2&&(y.a&3)==2&&!y.b)return 2;
 return 0;
}
void rewrite(vector<Cell>&z){
 int n=z.size();if(merge(z.back(),z[0]))rotate(z.begin(),z.end()-1,z.end());
 vector<Cell>r;r.reserve(n+2);
 for(int j=0;j<n;j++){
  Cell x=z[j];int a=x.a&3,b=x.b&3;
  if(j+1<n&&merge(x,z[j+1])){j++;r.push_back({x.a+z[j].a,x.b+z[j].b});}
  else if(a==b&&a==1){r.push_back({x.a,0});r.push_back({0,x.b});}
  else if(a==b&&a==2){r.push_back({0,x.b});r.push_back({x.a,0});}
  else r.push_back(x);
 }
 z=move(r);
}
struct Trace{u e=0,t=0,x=0,y=0;};
Trace run(vector<Cell> z,char r,int d,int H){
 Trace out;
 for(int t=0;t<H;t++){
  if(d<0)colourQ(z,r,d);
  int i=-1,j=-1,n=z.size();
  for(int k=0;k<n;k++){if(z[k].a&4)i=k;if(z[k].b&4)j=k;}
  assert(i!=-1&&j!=-1);
  int a=z[i].a&3,b=z[j].b&3;
  out.x|=u(a>>1)<<t;out.y|=u(b>>1)<<t;
  bool T=i==j;out.t|=u(T)<<t;
  bool E=T&&!(a==b&&a==(d>0?2:1));
  if(!T&&d>0&&(j+1)%n==i&&merge(z[j],z[i])==2)E=true;
  if(!T&&d<0&&(i+1)%n==j&&merge(z[i],z[j])==1)E=true;
  out.e|=u(E)<<t;
  if(r!='R')rewrite(z);
  if(d>0)colourQ(z,r,d);
 }
 return out;
}
constexpr int K=7;string laws="GFYSXVR";
struct Row{string w;Trace r[2][K];};
struct Plan{int x,y,h;Row v[2];};
using Vec=array<u,4>;
u mask(int h){return (1u<<h)-1;}
int binarypattern(Vec v,int h){
 for(auto&x:v)x&=mask(h);
 if(v[0]==v[1]&&v[1]==v[2]&&v[2]==v[3])return 0;
 if(v[0]==v[3]&&v[1]==v[2])return 1;
 if(v[0]==v[1]&&v[2]==v[3])return 2;
 if(v[0]==v[2]&&v[1]==v[3])return 3;
 return 4;
}
u change(Vec v){return (v[0]^v[1])|(v[0]^v[2])|(v[0]^v[3]);}
int first(u v){return v?1+__builtin_ctz(v):99;}
struct Direction{
 int h=0,ctl=0,rig=0,fixed=0,ctlfixed=0,rigfixed=0,own=0,raw=0;
};
Direction test(Plan &f,Plan &s,int d,int N){
 Trace *t[4]={f.v[0].r[d],f.v[1].r[d],s.v[0].r[d],s.v[1].r[d]};
 auto read=[&](int i,u Trace::*m){return Vec{t[0][i].*m,t[1][i].*m,t[2][i].*m,t[3][i].*m};};
 Vec e=read(0,&Trace::e);
 int h=first(change(e));
 Direction out;
 if(h>2*N || binarypattern(e,h)!=1)return out;
 out.h=h;
 u ctl=0;for(int i=1;i<K-1;i++)ctl|=change(read(i,&Trace::e));
 u rig=change(read(K-1,&Trace::x))|change(read(K-1,&Trace::y));
 u own=change(read(0,&Trace::x))|change(read(0,&Trace::y));
 out.ctl=first(ctl)>h;
 out.rig=first(rig)>h;
 out.own=first(own)>h;
 out.raw=first(change(read(0,&Trace::t)))>h;
 out.fixed=binarypattern(e,N)==1;
 out.ctlfixed=first(ctl)>N;
 out.rigfixed=first(rig)>N;
 return out;
}
using Counts=array<long long,15>;
string listw(Plan&f,Plan&s){return f.v[0].w+","+f.v[1].w+","+s.v[0].w+","+s.v[1].w;}
int main(int argc,char**argv){
 assert(argc==2);
 ofstream tab(string(argv[1])+"/survey.csv"),wits(string(argv[1])+"/hit.csv");
 tab<<"n,load,designs,plus,minus,both,controls,control_and_rigid,control_and_own,control_and_raw,control_and_raw_own,fixed,fixed_controls,fixed_controls_rigid,same_ready,fixed_controls_same_ready,control_and_frozen_B\n";
 wits<<"n,load,j,indexB,z00,z01,z10,z11,h_plus,h_minus,rigid,own,raw,fixed,fixed_rigid,staticB\n";
 for(int N=3;N<=7;N++){
  map<string,Counts> values;
  for(int a=1;a<=3;a++)for(int b=1;b<=3;b++)for(int other=1;other<=3;other++)
  for(int v=1;v<=3;v++)for(int t=v+1;t<=3;t++)
  for(int j=0;j<N;j++)for(int rank=0;rank<=1;rank++){
   string wgt;
   vector<Plan> choices;
   for(int h=0;h<N;h++)if(h!=j&&(h<j)==rank)
   for(int x=1;x<N;x++)for(int y=x+1;y<N;y++){
    Plan p;p.x=x;p.y=y;p.h=h;
    for(int swap=0;swap<2;swap++){
     vector<Cell> z(N);z[0].a=a+4;z[j].b=b+4;z[h].b=other;
     z[x].a=swap?t:v;z[y].a=swap?v:t;
     vector<int> w;for(auto q:z)w.push_back(m(q.a&3,q.b&3));
     auto &s=p.v[swap];s.w=word(w);if(wgt.empty())wgt=load(w);assert(wgt==load(w));
     for(int d=0;d<2;d++)for(int i=0;i<K;i++)s.r[d][i]=run(z,laws[i],d?-1:1,2*N);
    }
    choices.push_back(p);
   }
   for(int i=0;i<(int)choices.size();i++)for(int k=i+1;k<(int)choices.size();k++){
    auto&f=choices[i];auto&s=choices[k];
    auto&cnt=values[wgt];cnt[0]++;
    auto l=test(f,s,0,N),r=test(f,s,1,N);cnt[1]+=!!l.h;cnt[2]+=!!r.h;
    if(!l.h||!r.h)continue;
    cnt[3]++;bool c=l.ctl&&r.ctl,rig=l.rig&&r.rig,own=l.own&&r.own,raw=l.raw&&r.raw;
    bool fixed=l.fixed&&r.fixed,fixctl=fixed&&l.ctlfixed&&r.ctlfixed,fixrig=fixctl&&l.rigfixed&&r.rigfixed;
    cnt[4]+=c;cnt[5]+=c&&rig;cnt[6]+=c&&own;cnt[7]+=c&&raw;cnt[8]+=c&&raw&&own;
    cnt[9]+=fixed;cnt[10]+=fixctl;cnt[11]+=fixrig;cnt[12]+=l.h==r.h;cnt[13]+=fixctl&&(l.h==r.h);cnt[14]+=c&&(f.h==s.h);
    if(c)wits<<N<<","<<wgt<<","<<j<<","<<rank<<","<<listw(f,s)<<","<<l.h<<","<<r.h<<","<<rig<<","<<own<<","<<raw<<","<<fixctl<<","<<fixrig<<","<<(f.h==s.h)<<"\n";
   }
  }
  for(auto&it:values){tab<<N<<","<<it.first;for(auto v:it.second)tab<<","<<v;tab<<"\n";}
 }
}
