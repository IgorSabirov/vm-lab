#include <algorithm>
#include <array>
#include <cassert>
#include <fstream>
#include <iostream>
#include <map>
#include <string>
#include <tuple>
#include <vector>
#include <cstdint>
using namespace std;
// A and B have disjoint masks 5 and 10; F and CW map masks for one A.
constexpr int F[]={0,4,0,0,1,5}, CW[]={0,4,0,0,5,1}, CCW[]={0,5,0,0,1,4};
const string digits="0123456789ABCDEF";
using W=basic_string<unsigned char>;
string hexw(const W& w){string out;for(auto a:w) out+=digits.at(a);return out;}
W dec(const string& s){W w;for(auto a:s){assert(digits.find(a)!=string::npos);w+=digits.find(a);}return w;}
struct Patch{int at,mask,sub;};
int enc[16];
void prepare(int dir){
  for(int m=0;m<16;m++){
    const int *lut=(m&5)&&(m&10)?(dir>0?CW:CCW):F;
    enc[m]=lut[m&5]+2*lut[(m>>1)&5];
  }
}
void turn(W& w,vector<Patch>* v=nullptr){
  for(int j=0;j<int(w.size());j++){
    int c=w[j],b=enc[c];
    if(v&&(c&5)&&(c&10)) for(int bit=1;bit<3;bit++){
      int p=bit*5;
      if(((c&p)==p)!=((b&p)==p)){assert((b&p)!=bit*F[(c&p)/bit]);v->push_back({j,p,bit*F[(c&p)/bit]});}
    }
    w[j]=b;
  }
}
void shift(W& w,int dir){
  int n=w.size(),a=dir>0?0:n-1,last=n-1-a,first=w[a]&5;
  for(;a!=last;a+=dir) w[a]=(w[a]&10)|(w[a+dir]&5);
  w[last]=(w[last]&10)|first;
}
struct Obs{W action;int e=0;};
Obs rewrite(W& w,int dir){
  int n=w.size();Obs o;o.action.resize(n);
  for(int i=0;i<n;i++){
    int j=(i+1==n?0:i+1);
    o.action[i]=w[i]==3?1:w[i]==12?2:w[i]==1&&w[j]==2?3:w[i]==8&&w[j]==4?4:0;
  }
  W t;t.reserve(n+8);
  int cut=o.action.back()>2?n-1:0;
  for(int l=0;l<n;l++){
    int j=cut+l;if(j>=n)j-=n;
    switch(o.action[j]){
      case 1:t+=1;t+=2;o.e+=dir>0;break;
      case 2:t+=8;t+=4;o.e+=dir<0;break;
      case 3:t+=3;l++;o.e+=dir<0;break;
      case 4:t+=12;l++;o.e+=dir>0;break;
      default:t+=w[j];o.e+=bool((w[j]&5)&&(w[j]&10));break;
    }
  }
  w=move(t);return o;
}
Obs tick(W& w,int dir,vector<Patch>* v=nullptr){
  if(dir<0)shift(w,dir);
  Obs o=rewrite(w,dir);
  if(dir>0)shift(w,dir);
  turn(w,v);return o;
}
int rotation(const W& x,const W& y,const W* xb=nullptr,const W* yb=nullptr){
  if(x.size()!=y.size())return -1;
  for(size_t p=0;p<x.size();p++)if(x[p]==y[0]&& (x+x).compare(p,x.size(),y)==0&&(!xb||(xb->size()==x.size()&&yb->size()==x.size()&&(*xb+*xb).compare(p,xb->size(),*yb)==0)))return int(p);
  return -1;
}
struct Tot{long long n=0,nd=0,nI=0,nE=0,none=0,ahead=0,tie=0,late=0,open=0;int maxI=-1,maxE=-1,maxgap=-1;};
using Key=tuple<int,int,int>;
using Hist=tuple<int,int,int,int,int,int>;
map<Key,Tot> counts;
map<Hist,long long> hist;
int main(){
  ifstream f("G3.csv");string row;getline(f,row);int rows=0;ofstream wit("witness_pair.csv");
  wit<<"start,dir,k,l,baseAlso,tweaks,postL,alt,first_I,first_E,return_step,rotation\n";
  while(getline(f,row)){
    rows++;string start=row.substr(0,row.find(','));W init=dec(start);
    string e=row.substr(row.rfind(',')+1);if(e.back()=='\r')e.pop_back();int period=e.size();
    for(int dir:{1,-1}){
      prepare(dir);W w=init;
      int adj=dir>0;
      vector<Patch> avail;
      if(dir>0){assert(rewrite(w,dir).e==e.front()-48);shift(w,dir);}
      turn(w,&avail);
      W anchor=w;
      for(int k=0;k<72;k++){
        W post=w;
        auto v=move(avail);avail.clear();
        Obs base=tick(w,dir,&avail);
        auto clock=[&](int u){int q=(k+adj+u)%period;return e[dir>0?q:period-1-q]-48;};
        assert(base.e==clock(0));
        for(auto [j,p,a]:v){
          W tmp=post,ref1=post;tmp[j]^=(tmp[j]&p)^a;
          vector<Patch> bv,tv;
          for(int h=1;h<=71;h++){
            bv.clear();tv.clear();
            Obs x=tick(ref1,dir,&bv),y=tick(tmp,dir,&tv);
            if(x.action!=y.action)break;
            assert(x.e==y.e);
            for(auto [j2,p2,a2]:tv){
              int also=0,seam=(k+h>=72);
              for(auto bb:bv)if(bb.at==j2&&bb.mask==p2)also=1;
              W alt=tmp;alt[j2]^=(alt[j2]&p2)^a2;
              W ref=ref1,orig=alt;int firstI=-1,firstE=-1,ret=-1,rot=-1;
              for(int u=0;u<720;u++){
                Obs b=tick(alt,dir);
                if(firstI<0){
                  Obs a=tick(ref,dir);assert(a.e==clock(u+h));
                  if(a.action!=b.action)firstI=u+adj;
                }
                if(firstE<0&&b.e!=clock(u+h))firstE=u+adj;
                if(firstE>=0&&firstI>=0)break;
                if((u+1)%period==0){
                  rot=firstI<0?rotation(alt,orig,&ref,&ref1):rotation(alt,orig);
                  if(rot>=0){ret=u+1;break;}
                }
              }
              auto& c=counts[{dir,seam,also}];c.n++;
              if(firstI>=0&&firstE>=0){
                c.nd++;c.ahead+=firstI<firstE;c.tie+=firstI==firstE;c.late+=firstI>firstE;c.maxgap=max(c.maxgap,firstE-firstI);
              }else if(ret<0)c.open++;else if(firstI>=0)c.nI++;else if(firstE>=0)c.nE++;else c.none++;
              c.maxI=max(c.maxI,firstI);c.maxE=max(c.maxE,firstE);
              hist[{dir,seam,also,firstI,firstE,ret}]++;
              if((firstI<0)!=(firstE<0)||(!(firstI>=0&&firstE>=0)&&ret<0)){
                wit<<start<<','<<dir<<','<<k<<','<<k+h<<','<<also<<','<<j<<(p==5?'A':'B')<<' '<<j2<<(p2==5?'A':'B')<<','<<hexw(ref1)<<','<<hexw(orig)<<','<<firstI<<','<<firstE<<','<<ret<<','<<rot<<'\n';
              }
            }
          }
        }
      }
      assert(rotation(w,anchor)>=0);
    }
    if(rows%200==0)cerr<<"row "<<rows<<"\n";
  }
  assert(rows==1653);
  ofstream H("hist_pair.csv");H<<"dir,seam,baseAlso,first_I,first_E,return_step,count\n";
  for(auto [key,n]:hist){auto [d,m,s,i,e,r]=key;H<<d<<','<<m<<','<<s<<','<<i<<','<<e<<','<<r<<','<<n<<'\n';}
  cout<<"dir,seam,baseAlso,n,both_changed,I_only,E_only,neither,I_before_E,tie,E_before_I,unresolved,maxI,maxE,maxEminusI\n";
  for(auto [key,c]:counts){
    auto [d,m,s]=key;
    cout<<d<<','<<m<<','<<s<<','<<c.n<<','<<c.nd<<','<<c.nI<<','<<c.nE<<','<<c.none<<','<<c.ahead<<','<<c.tie<<','<<c.late<<','<<c.open<<','<<c.maxI<<','<<c.maxE<<','<<c.maxgap<<'\n';
  }
  return 0;
}
