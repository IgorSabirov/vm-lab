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
// This passive test scans all sites, including the natural candidates for the
// existing W/R gate. It does NOT run the gate or pick a tagged particle.
// The question is whether the aggregate number of unequal-colour encounters
// can differ strictly after a substitution while commands I and clock E agree.
int eligible(const W& w){
  int n=0;
  for(int m:w) n+=bool((m&5) && (m&10) && (m&5)!=((m&10)>>1));
  return n;
}
int main(int argc, char **argv){
  assert(argc==2);
  map<tuple<int,int,int>,int> counts2;
  map<tuple<int,int>,int> examples;
  ifstream f(argv[1]);string row;getline(f,row);int rows=0;ofstream wit("flags_examples.csv");
  wit<<"start,dir,k_zero_based,order,tweaks,postL,alt,first_diff_after,base_count,alt_count,return,rotation\n";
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
        for(unsigned bits=1;bits<(1u<<v.size());bits++){
          W alt=post;int sites=0,last=-1,order=0;
          for(unsigned i=0;i<v.size();i++)if(bits>>i&1){
            auto [j,p,a]=v[i];alt[j]^=(alt[j]&p)^a;sites+=last!=j;last=j;order++;
          }
          int first=-1,n0=-1,n1=-1; W ref=post,orig=alt;int firstI=-1,firstE=-1,ret=-1,rot=-1;
          for(int u=0;u<720;u++){
            Obs b=tick(alt,dir);
            if(firstI<0){
              Obs a=tick(ref,dir);assert(a.e==clock(u));
              if(a.action!=b.action)firstI=u+adj;
              // u+1 autonomous ticks later. For dir=-1 eligibility is tested
              // just before inverse L. Ordinary L and L^-1 preserve eligibility
              // because they apply one permutation to both colours in a pair.
              if(first<0 && eligible(ref)!=eligible(alt)){
                first=u+1; n0=eligible(ref); n1=eligible(alt);
              }
            }
            if(firstE<0&&b.e!=clock(u))firstE=u+adj;
            if(firstE>=0&&firstI>=0)break;
            if((u+1)%period==0){
              rot=firstI<0?rotation(alt,orig,&ref,&post):rotation(alt,orig);
              if(rot>=0){ret=u+1;break;}
            }
          }
          if(firstI<0&&firstE<0){
            assert(ret>=0 && rot>=0);
            counts2[{dir,order,first}]++;
            if(examples[{dir,order}]++==0){
              wit<<start<<','<<dir<<','<<k<<','<<order<<',';
              for(unsigned i=0;i<v.size();i++)if(bits>>i&1)wit<<v[i].at<<(v[i].mask==5?'A':'B')<<' ';
              wit<<','<<hexw(post)<<','<<hexw(orig)<<','<<first<<','<<n0<<','<<n1<<','<<ret<<','<<rot<<'\n';
            }
          }
        }
      }
      assert(rotation(w,anchor)>=0);
    }
  }
  assert(rows==1653);
  cout<<"dir,ports,first_diff_after,cases\n";
  for(auto [key,num]:counts2){
    auto [d,m,x]=key;
    cout<<d<<","<<m<<","<<x<<","<<num<<"\n";
  }
}
