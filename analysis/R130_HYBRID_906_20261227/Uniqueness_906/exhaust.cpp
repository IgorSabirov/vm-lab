// g++ -std=c++17 -O3 exhaust.cpp -o exhaust && ./exhaust > census.txt
// Exhaustive census of local permutations preserving A/B occupation after QI.
// Profiles are for X_1. Only cyclic words are quotiented, not reflections.
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <map>
#include <numeric>
#include <string>
#include <utility>
using namespace std;
#ifdef SECOND_PASS
constexpr int CUT=11;
#else
constexpr int CUT=5;
#endif
using P=array<int,9>; // 3*(colour_A-1) + colour_B-1.  11=0, 22=4, 33=8.
P inv(P p){P q;for(int i=0;i<9;i++)q[p[i]]=i;return q;}
P product3(array<int,3> a,array<int,3> b){
 P x;for(int i=0;i<9;i++)x[i]=3*a[i/3]+b[i%3];return x;
}
P sig(int a,int b,int c){return product3({a,b,c},{a,b,c});}
bool fact(const P &p){
 for(int i=0;i<9;++i) if(p[i]/3!=p[3*(i/3)]/3 || p[i]%3!=p[i%3]%3)return false;
 return true;
}
int swapPorts(int c){return 3*(c%3)+c/3;}
bool sym(const P &p){
 for(int i=0;i<9;i++)if(swapPorts(p[i])!=p[swapPorts(i)])return false;
 return true;
}
struct Law{
 P free[6],hit,undoHit;
 void setFree(P p){
  iota(free[0].begin(),free[0].end(),0);
  for(int j=1;j<6;j++)for(int i=0;i<9;i++)free[j][i]=p[free[j-1][i]];
  for(int i=0;i<9;i++)assert(p[free[5][i]]==i);
 }
};
struct Ring{
 int n=1,d=0,c=0;
 // d is distance B -> A along the cyclic word. c packs the two port colours.
 void I(){
  if(!d){
   if(c==0){d=n;++n;}
   else if(c==4){d=1;++n;}
  }else if((d==n-1 && c==0) || (d==1 && c==4)){--n;d=0;}
 }
 void plus(const Law &l){
  I();d=d?d-1:n-1;c=d?l.free[1][c]:l.hit[c];
 }
 void minus(const Law &l){
  c=d?l.free[5][c]:l.undoHit[c];d=(d+1==n)?0:d+1;I();
 }
 bool start()const{return n==1 && c==0;}
 // Return to d in {0,1,n-1}. Number of ticks is affine in n;
 // the result is its coefficient of n (0 or 1) when n>=5.
 int compressed(const Law &l,bool rev){
  assert(d==0 || d==1 || d==n-1);
  if(!rev){
   plus(l);
   if(d>1 && d<n-1){
    c=l.free[(d-1)%6][c];d=1;return 1;
   }
  }else if(n>3 && d==1){
   c=l.free[(6-(n-2)%6)%6][c];d=n-1;I();return 1;
  }else minus(l);
  return 0;
 }
};
using Rate=pair<int,int>; // lim N(t)^2 / |t| in lowest terms. 0/1 is bounded.
struct Stamp{int gen=0,n=0,legs=0;};
static Stamp where[6*3*9];
static int generation=0;
static int maxEvents=0;
Rate rate(const Law &l,bool rev){
 Ring z;int legs=0;int g=++generation;
 for(int i=1;;i++){
  assert(i<100000 && generation<2000000000);
  if(z.n<CUT){g=++generation;}
  else{
   int key=27*(z.n%6)+9*(z.d==0?0:(z.d==1?1:2))+z.c;
   auto &w=where[key];
   if(w.gen==g){
    int h=z.n-w.n,b=legs-w.legs;
    if(h>0){
     int v=gcd(2*h,b);maxEvents=max(maxEvents,i);
     return {2*h/v,b/v};
    }
    assert(h<0);
   }
   w={g,z.n,legs};
  }
  legs+=z.compressed(l,rev);
  if(z.start()){maxEvents=max(maxEvents,i);return {0,1};}
 }
}
bool prefix(const Law &l,int t){
 const int plusN[]={1,2,3,3,3,3,4,4,4,5};
 const int minusN[]={1,1,2,3,4,4,4,5,6,6};
 Ring u,v;
 for(int j=1;j<=t;j++){
  u.plus(l);v.minus(l);
  if(u.n!=plusN[j] || v.n!=minusN[j])return false;
 }
 return true;
}
bool xtwo(const Law &l){
 Ring u;u.n=2;
 for(int j:{3,2,1,2,2,2,3}){u.plus(l);if(u.n!=j)return false;}
 return true;
}
using Counts=array<long long,8>;
map<string,Counts> totals;
map<pair<Rate,Rate>,long long> spectrum;
void add(Counts &x,Rate a, Rate b,bool eq4,bool eq2,bool masks){
 x[0]++; x[1]+=a.first!=0; x[2]+=a!=b;
 x[3]+=a==Rate{2,1} && b==Rate{4,1};
 x[4]+=eq4; x[5]+=eq4 && eq2; x[6]+=masks; x[7]+=a.first!=0 && a==b;
}
int main(){
 Law l;auto s=sig(1,0,2),cycle=sig(1,2,0);auto &all=totals["all"];
 array<int,3> a{0,1,2}, b=a;
 do{do{
  l.setFree(product3(a,b));
  auto &p=l.hit;iota(p.begin(),p.end(),0);
  do{
   l.undoHit=inv(p);
   Rate u=rate(l,false),v=rate(l,true);
   assert((u.first==0)==(v.first==0));
   spectrum[{u,v}]++;
   bool eq4=prefix(l,4);
   bool cond=(l.free[1]==s && p[0]==4 && p[4]!=0 && p[p[4]]==0);
   assert(eq4==cond);
   bool eq2=eq4 && xtwo(l);
   bool masks=(l.free[1]==s && p[0]==4 && p[4]==8 && p[8]==0);
   assert(eq2==masks);
   if(eq4){assert(prefix(l,9));assert((u==Rate{2,1} && v==Rate{4,1}));}
   add(all,u,v,eq4,eq2,masks);
   if(p!=l.free[1]) add(totals["contact_dependent"],u,v,eq4,eq2,masks);
   if(l.free[1]==s) add(totals["fixed_isolated_swap"],u,v,eq4,eq2,masks);
   if(a==b && sym(p))add(totals["port_symmetric"],u,v,eq4,eq2,masks);
   if(fact(p)){
    add(totals["factorized"],u,v,eq4,eq2,masks);
    if(a==b && sym(p)){
     add(totals["same_per_port"],u,v,eq4,eq2,masks);
     if(l.free[1]==s || l.free[1]==cycle)
      if(p==s || p==cycle) add(totals["xor"],u,v,eq4,eq2,masks);
    }
   }
  }while(next_permutation(p.begin(),p.end()));
 }while(next_permutation(b.begin(),b.end()));}while(next_permutation(a.begin(),a.end()));
 cout<<"class total unbounded unequal_rates rates_2_4 X1_exact_N X1_X2_exact_N X1_exact_words equal_unbounded\n";
 for(const auto &k:totals){cout<<k.first;for(auto count:k.second)cout<<" "<<count;cout<<"\n";}
 cout<<"max_events "<<maxEvents<<"\n";
 cout<<"plus_rate minus_rate count\n";
 for(auto &e:spectrum){
  auto x=e.first.first,y=e.first.second;
  cout<<x.first<<"/"<<x.second<<" "<<y.first<<"/"<<y.second<<" "<<e.second<<"\n";
 }
}

