// One anonymous snapshot, vs a clocked frame. The observer sees positions only.
// No history is used for the filter. Iterate the full 49 x 1296 family.
#include <array>
#include <algorithm>
#include <cassert>
#include <string>
#include <map>
#include <iostream>
#include <set>
#include <vector>
using namespace std;
using W=vector<int>;
using L=array<int,16>;
const int N=32;
int mask(int a,int b){return (a&1)+2*(a&2)+2*(b&1)+4*(b&2);}
L table(string s){
 L f{};for(int i=0;i<4;i++)for(int j=0;j<4;j++){
 int a=i?s[(j?6:0)+i-1]-'0':0,b=j?s[(i?9:3)+j-1]-'0':0;
 f[mask(i,j)]=mask(a,b);
 }return f;
}
W I(const W& x){
 W y;y.reserve(x.size()+6);int n=x.size();
 auto join=[](int a,int b){return (a==1&&b==2)||(a==8&&b==4);};
 for(int i=0;i<n;++i){
  int a=x[i],b=x[(i+1)%n],p=x[(i+n-1)%n];
  if(join(p,a))continue;
  if(join(a,b))y.push_back(a+b);
  else if(a==3){y.push_back(1);y.push_back(2);}
  else if(a==12){y.push_back(8);y.push_back(4);}
  else y.push_back(a);
 }return y;
}
W nextw(W x,const L& f,int d){
 if(d==1)x=I(x);else for(int&a:x)a=f[a];
 int n=x.size(); W y(n);
 for(int i=0;i<n;++i){int v=(x[i]&10)|(x[(i+n+d)%n]&5);y[i]=d==1?f[v]:v;}
 return d==1?y:I(y);
}
string occ(const W&x){
 string a;
 for(int v:x)a+=char('0'+bool(v&5)+2*bool(v&10));
 string b=a+a;int k=0;
 for(int i=1;i<int(a.size());++i)if(b.compare(i,a.size(),b,k,a.size())<0)k=i;
 return b.substr(k,a.size());
}
vector<string> traces(W a,string law){
 L f=table(law),b{};for(int i=0;i<16;i++)b[f[i]]=i;
 vector<string> r(2*N+1);r[N]=occ(a);
 for(int d:{1,-1}){
 W x=a;
 for(int j=1;j<=N;j++){
   x=nextw(x,d==1?f:b,d);
   r[N+j*d]=occ(x);
 }}
 return r;
}
int main(){
 vector<string> p;string x="123";do p.push_back(x);while(next_permutation(x.begin(),x.end()));
 string zs="679BDEF",truth="213213231231";
 auto seed=[](char a,char b){auto num=[](char c){return c>'9'?c-'A'+10:c-'0';};return W{0,9,num(a),6,0,9,num(b),6};};
 map<string,vector<string>> gold;
 for(string v:{"69","7B","DE","FF"})gold[v]=traces(seed(v[0],v[1]),truth);
 vector<map<string,set<string>>> timed(2*N+1);
 map<string,set<string>> loose;
 for(auto&[key,v]:gold)for(int i=0;i<=2*N;i++){timed[i][v[i]];loose[v[i]];}
 int total=0;
 for(string a:p)for(string b:p)for(string c:p)for(string d:p){
  string law=a+b+c+d;
  for(char i:zs)for(char j:zs){
   auto r=traces(seed(i,j),law);total++;
   for(int u=0;u<=2*N;u++){
    auto it=timed[u].find(r[u]);if(it!=timed[u].end())it->second.insert(law);
    auto jt=loose.find(r[u]);if(jt!=loose.end())jt->second.insert(law);
   }
  }
 }
 assert(total==63504);
 cout<<"centres,t,occupancy,known_time,unknown_time_in_window\n";
 for(auto&[key,v]:gold)for(int i=0;i<=2*N;i++){
  assert(timed[i][v[i]].count(truth));cout<<key<<","<<i-N<<","<<v[i]<<","<<timed[i][v[i]].size()<<","<<loose[v[i]].size()<<"\n";
 }
}
