// Full R130 ring. Tags move passively and cannot enter test for interaction.
// p is a token label plus the deck number times K. The base sheet is zero.
#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <array>
#include <cstdint>
#include <cassert>
#include <algorithm>
#include <iomanip>
#include <sstream>
using namespace std;
using u64=uint64_t;
constexpr int K=32768;
struct Node {int type,a,b;u64 hash;};
struct Names {
 vector<Node> v; int vacant=-1;
 int add(int type,int a,int b=0){
    u64 h= type==0 ? (u64)a+1 : 97ULL*type+v[a].hash*1000003ULL+(type==3?v[b].hash*1000033ULL:0);
    Node item{type,a,b,h};
    if(vacant==-1){v.push_back(item); return (int)v.size()-1;}
    int id=vacant;vacant=v[id].a;v[id]=item;return id;
 }
 void drop(int p){assert(v[p].type>0); v[p].type=-1;v[p].a=vacant; vacant=p;}
 pair<int,int> split(int p){
    Node a=v[p];assert(a.type>=0);
    if(a.type==3){drop(p);return {a.a,a.b};}
    int l=add(1,p),r=add(2,p);return {l,r};
 }
 int join(int x,int y){
    Node a=v[x],b=v[y]; assert(x!=y&&a.type>=0&&b.type>=0);
    if(a.type==1 && b.type==2 && a.a==b.a){drop(x);drop(y);return a.a;}
    return add(3,x,y);
 }
};
struct Cell {int name,code,t[4];};
Cell plusSheet(Cell x){for(int &i:x.t)if(i)i+=K; return x;}
static ofstream events,frames,sums;
struct Ring {
 string id,word;
 char law;int sign,T,lanes,detail,labels;
 bool plus,js;
 long long visits=0,nev=0;int peak=0;
 Names nm;vector<Cell> x,y;
 Ring(string label,char rule,string w,int s,int t,int flag):id(label),word(w),law(rule),sign(s),T(t),detail(flag){
   lanes=law=='X'?2:1;js=law=='B'||law=='C';
   plus=law=='A'||law=='B'||law=='X';
   if(sign<0&&!js)plus=!plus;
   labels=0;
   for(int i=0;i<(int)w.size();i++){
      int c=stoi(w.substr(i,1),nullptr,16);assert(c<(1<<(2*lanes)));
      Cell a{nm.add(0,i),c,{}};
      for(int j=0;j<2*lanes;j++) if(c&(1<<j)) a.t[j]=++labels;
      x.push_back(a);
   }
   assert(labels<K&&T<12000);
 }
 int merge(int a,int b)const{return (a==1&&b==2)?3:((lanes==2&&a==8&&b==4)?12:0);}
 void emit(int t,int kind,int i,int j,int pos){
   assert(i&&j); if(i%K>j%K)swap(i,j);
   int u=i%K,v=j%K; assert(u!=v);
   ++nev;
   events<<id<<','<<sign<<','<<t<<','<<u<<','<<v<<','<<(i/K-j/K)<<','<<kind<<','<<pos<<'\n';
 }
 void contact(int t=-1){
   int n=x.size(),cut=merge(x.back().code,x[0].code)?1:0;
   u64 ch=0,nh=0;
   if(t>=0&&(detail||t==0||t==T)){
          for(int i=0;i<n;i++){
             ch=ch*65599ULL+x[i].code+1;
             nh=nh*65599ULL+nm.v[x[i].name].hash;
          }
   }
   if(cut){x.push_back(plusSheet(x[0]));}
   y.clear();if(y.capacity()<size_t(n))y.reserve(2*n);
   int sp=0,mg=0;
   for(int j=cut;j<n+cut;){
      const Cell &a=x[j];int m=(j+1<n+cut)?merge(a.code,x[j+1].code):0;
      if(m){
          const Cell &b=x[j+1];int i=m==3?0:3,h=m==3?1:2;
          if(t>=0)emit(t,-m,a.t[i],b.t[h],j);
          Cell c{nm.join(a.name,b.name),m,{}};
          c.t[i]=a.t[i];c.t[h]=b.t[h];y.push_back(c);
          j+=2;mg++;
      }else if(a.code==3||(lanes==2&&a.code==12)){
          int i=a.code==3?0:3,h=a.code==3?1:2;
          if(t>=0)emit(t,a.code,a.t[i],a.t[h],j);
          auto [l,r]=nm.split(a.name);
          Cell c{l,1<<i,{}},d{r,1<<h,{}};
          c.t[i]=a.t[i];d.t[h]=a.t[h];y.push_back(c);y.push_back(d);
          j++;sp++;
      }else{y.push_back(a);j++;}
   }
   if(t>=0){
       visits+=n; peak=max(peak,n);
       if(detail||t==0||t==T){
          frames<<id<<','<<sign<<','<<t<<','<<n<<','<<sp<<','<<mg<<','<<ch<<','<<nh<<'\n';
       }
   }
   assert((int)y.size()==n+sp-mg);x.swap(y);
 }
 void flow(bool backwards){
   bool q=backwards&&!js?!plus:plus;
   const int m1=lanes==1?1:5,m2=2*m1;
   int n=x.size();y.clear();if(y.capacity()<size_t(n))y.reserve(2*n);
   auto [first,r]=nm.split(x[0].name);
   for(int i=0;i<n;i++){
      const Cell &a=x[i];Cell b=(i+1==n)?plusSheet(x[0]):x[i+1];
      int left=first;
      if(i+1<n){auto lr=nm.split(b.name);left=lr.first;
         int z=nm.join(r,left);r=lr.second;left=z;
      }else left=nm.join(r,first);
      int lo=q?m2:m1;
      int s=(a.code&lo)|(b.code&(lo^m1^m2));
      Cell c{left,js?((s&1)*2+(s>>1)):s,{}};
      for(int j=0;j<lanes*2;j++)c.t[j^int(js)]=((1<<j)&lo)?a.t[j]:b.t[j];
      y.push_back(c);
   }x.swap(y);
 }
 bool restored(){
    if(x.size()!=word.size())return false;
    int k=0;
    for(int i=0;i<(int)x.size();i++)if(x[i].name==0)k=i;
    int tag=0;
    for(int i=0;i<(int)x.size();i++){
       auto p=x[(i+k)%x.size()];if(p.name!=i||p.code!=stoi(word.substr(i,1),nullptr,16))return false;
       for(int j=0;j<lanes*2;j++){
          if(p.code&(1<<j)){if(p.t[j]%K!=++tag)return false;}else if(p.t[j]!=0)return false;
       }
    }return true;
 }
 void go(){
   if(sign<0)contact(); // post-contact cut of the SAME origin event
   for(int t=0;t<T;t++){contact(t);flow(false);}
   contact(T);contact();  // read last events, undo read
   for(int i=0;i<T;i++){flow(true);contact();}
   if(sign<0)contact();
   bool ok=restored();assert(ok);
   sums<<id<<','<<sign<<','<<T<<','<<word.size()<<','<<labels<<','<<nev<<','<<peak<<','<<visits<<','<<nm.v.size()<<','<<ok<<'\n';
 }
};
int main(int argc,char** argv){
 assert(argc==3);ios_base::sync_with_stdio(false);
 ifstream p(argv[1]);string root=argv[2];assert(p);
 events.open(root+"/events.csv");frames.open(root+"/frames.csv");sums.open(root+"/rays.csv");
 assert(events&&frames&&sums);
 events<<"case,ray,t,tag1,tag2,deck,kind,position\n";frames<<"case,ray,t,n,split,merge,bits_hash,names_hash\n";
 sums<<"case,ray,T,n0,tags,events,peak,visits,name_pool,restored\n";
 string id,w;char k;int T,flag;
 while(p>>id>>k>>w>>T>>flag){
  assert(w.size()&&T>0&&string("ABCDX").find(k)!=string::npos);
  for(int s:{1,-1})Ring(id,k,w,s,T,flag).go();
 }
 assert(p.eof());events.flush();frames.flush();sums.flush();assert(events&&frames&&sums);
}
