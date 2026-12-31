// Independent evolution of unlabelled G3. Exchange L outputs only where M flips.
// On each such event compare E to the original schedule, without preselecting a read.
#include <iostream>
#include <fstream>
#include <sstream>
#include <string>
#include <cassert>
#include <array>
#include <vector>
#include <algorithm>
#include <map>
using namespace std;
string digits="0123456789ABCDEF";
string show(string x){for (auto &c:x)c=digits.at(c);return x;}
string shiftA(string x,int d){
  string y=x; int n=x.size();
  for(int j=0;j<n;j++)y[j]=(x[j]&10)|(x[(j+n+d)%n]&5);return y;
}
// Simultaneous rewrite, choose a cut avoiding a join.
string commands(const string& x){
  string out(x.size(),'0');
  for(int j=0;j<int(x.size());j++){
    int c=x[j],n=x[(j+1)%x.size()];
    out[j]=c==3?'a':c==12?'b':c==1&&n==2?'c':c==8&&n==4?'d':'0';
  }
  return out;
}
int I(string &x,int d){
  auto join=[](int a,int b){return a==1&&b==2?3:a==8&&b==4?12:0;};
  if(join(x.back(),x.front()))rotate(x.begin(),x.end()-1,x.end());
  string y;int E=0;
  for(size_t j=0;j<x.size();j++){
    int c=x[j],h=j+1<x.size()?join(c,x[j+1]):0;
    E+=bool((c&5)&&(c&10))-(c==(d>0?12:3))+(h==(d>0?12:3));
    if(h){y+=char(h);j++;}
    else if(c==3){y+=char(1);y+=char(2);}
    else if(c==12){y+=char(8);y+=char(4);}
    else y+=char(c);
  }
  x=y;return E;
}
struct Change {int j,b,c;};
string L(string x,int d,vector<Change>*v=nullptr){
  for(int j=0;j<int(x.size());j++){
    int t=x[j],u=0;
    bool pair=(t&5)&&(t&10);
    for(int q=0;q<2;q++){
      int mask=(t>>q)&5,a=mask==5?3:mask==4?2:mask;
      if(!a)continue;
      int f=a==3?3:3-a, m=pair?(a+2+d)%3+1:f;
      auto code=[](int i){return i==3?5:i==2?4:1;};
      u|=code(m)<<q;
      if(v&&(m==3)!=(a==3))v->push_back({j,q,code(f)});
    }x[j]=char(u);
  }return x;
}
struct Trial {int mismatch=-1, first=-1, period=0, unequal_length=-1; string e;};
Trial test(string x, string y, int d, int limit) {
 string a=x,b=y; Trial r;
 for(int k=0;k<limit;k++){
   if(d<0){x=shiftA(x,d);y=shiftA(y,d);}
   if(r.first<0 && commands(x)!=commands(y))r.first=k;
   int t=I(x,d);
   if(t!=I(y,d)){r.mismatch=k;return r;}
   r.e+=digits.at(t);
   if(x.size()!=y.size()&&r.unequal_length<0)r.unequal_length=k;
   if(d>0){x=shiftA(x,d);y=shiftA(y,d);}
   x=L(x,d);y=L(y,d);
   if(x.size()==a.size() && y.size()==b.size() && (x+x).find(a)!=string::npos && (y+y).find(b)!=string::npos) {
     if(r.first<0){
       bool together=false;
       for(int j=0;j<a.size();j++)if((x+x).substr(j,a.size())==a && (y+y).substr(j,b.size())==b)together=true;
       if(!together)continue;
     }
     r.period=k+1;return r;
   }
 }
 return r;
}
int main(int argc,char**argv){
 int lo=1,hi=4,limit=720;
 if(argc>1)lo=stoi(argv[1]);if(argc>2)hi=stoi(argv[2]);if(argc>3)limit=stoi(argv[3]);
 cout<<"sign,pre,post,alt,mask,first_I,first_dN,period,E,single_break_all,distinct_cells\n";
 cerr<<"n,d,arity,all,diffE,sameE_sameI,sameE_diffI,open\n";
 for(int n=lo;n<=hi;n++)for(int d:{1,-1}){
 map<int,array<long,5>> tally;
 for(int j=0;j<(1<<(n*4));j++){
   string x(n,0);for(int k=0;k<n;k++)x[k]=(j>>(k*4))&15;
   bool ok=true;for(int k=1;k<n;k++)if((x+x).compare(k,n,x)<0){ok=false;break;}if(!ok)continue;
   vector<Change>v;
   string a=L(x,d,&v);
   auto apply=[&](int mask){string y=a;
   for(int k=0;k<v.size();k++)if(mask&(1<<k)){
     auto [i,b,c]=v[k];y[i]=(y[i]&~(5<<b))|(c<<b);
   }return y;};
   for(int m=1;m<(1<<v.size());m++){
     int ar=__builtin_popcount(m);if(ar<2)continue;
     auto&cnt=tally[ar];cnt[0]++;
     string b=apply(m);
     auto r=test(a,b,d,limit);
     if(r.mismatch>=0)cnt[1]++;
     else if(!r.period)cnt[4]++;
     else if(r.first<0)cnt[2]++;
     else{
       cnt[3]++;
       int occupied=0;bool single=true;
       for(int k=0;k<v.size();k++)if(m&(1<<k)){occupied|=1<<v[k].j;single &= test(a,apply(1<<k),d,limit).mismatch>=0;}
       cout<<d<<","<<show(x)<<","<<show(a)<<","<<show(b)<<","<<m<<","<<r.first<<","<<r.unequal_length<<","<<r.period<<","<<r.e<<","<<single<<","<<__builtin_popcount(occupied)<<"\n";
     }
   }
 }
 for(auto [ar,cnt]:tally){cerr<<n<<","<<d<<","<<ar;for(long c:cnt)cerr<<","<<c;cerr<<"\n";}
 }
}
