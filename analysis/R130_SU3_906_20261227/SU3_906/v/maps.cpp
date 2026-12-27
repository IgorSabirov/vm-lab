// Full 32 by 32 board, no target mapping as input.
#include <array>
#include <bit>
#include <iostream>
#include <fstream>
#include <cstdint>
#include <algorithm>
#include <cassert>
using namespace std;
using U=uint32_t;
using row=array<U,32>;
struct Board {row p{},x{}; bool operator==(const Board&)const=default;};
template<int d,int m> Board step(const Board& a){
 const row &x=d==1?a.x:a.p,&p=d==1?a.p:a.x;
 Board b; auto& z=d==1?b.x:b.p;
 for(int i=0;i<32;i++){
  U n=x[(i+31)&31],s=x[(i+1)&31],l=rotl(x[i],1),r=rotr(x[i],1);
  U lo=n^s^l^r, hi=(n&s)^(l&r)^((n^s)&(l^r)), ban=rotl(n|s,1)|rotr(n|s,1);
  z[i]=p[i]^((m==1?(lo&~hi):(lo^hi))&~ban);
 }
 (d==1?b.p:b.x)=x;return b;
}
void put(Board& b,int i,int j,int c){
 b.p[j]|=(c&1u)<<i;b.x[j]|=(c>>1u)<<i;
}
int mid(const Board& b){return (b.p[16]>>16&1)+2*(b.x[16]>>16&1);}
bool outside(const Board& a,const Board& b){
 for(int j=0;j<32;j++)if(((a.p[j]^b.p[j])|(a.x[j]^b.x[j]))&~(U(j==16)<<16))return false;
 return true;
}
string show(int c){string s;for(int i=0;i<4;i++,c/=4)s+=char('0'+(c&3));return s;}
string grid(int k){
 string z;for(int i=0;i<9;i++){if(i==4)z+='*';else{z+=char('0'+(k&3));k>>=2;}}return z;
}
const int T=32;
ofstream stats("maps.csv"),runs("events.csv"),byenv("contexts.csv");
struct Ag {int n=0,n3=0,out3=0,out4=0,first=-1,ex3=-1,ex4=-1;};
bool perm(int code){string a=show(code);sort(a.begin(),a.end());return a=="0123";}
template<int d,int m> void run(){
 auto totals=new Ag[T+1][256]();
 int verified=0;
 for(int key=0;key<65536;key++){
  Board z;string pattern=grid(key);bool clear=pattern.find('3')==string::npos;
  for(int i=0;i<9;i++)if(i!=4)put(z,15+i%3,15+i/3,pattern[i]-'0');
  array<Board,4> b;array<bool,256> seen{};
  for(int j=0;j<4;j++){b[j]=z;put(b[j],16,16,j);}
  string history;
  for(int t=1;t<=T;t++){
   int word=0;
   for(int k=0;k<4;k++){
    auto y=step<d,m>(b[k]);assert((step<-d,m>(y)==b[k]));verified++;
    b[k]=y;word|=mid(y)<<(2*k);
   }
   auto& q=totals[t][word];q.n++;q.n3+=clear;if(q.first<0)q.first=key;
   if(!(word&3)&&perm(word)){
    bool sep3=outside(b[1],b[2])&&outside(b[2],b[3]);
    bool sep4=sep3&&outside(b[0],b[1]);
    if(sep3){q.out3++;if(q.ex3<0)q.ex3=key;}
    if(sep4){q.out4++;if(q.ex4<0)q.ex4=key;}
    if(!seen[word]){history+=(history.empty()?"":" ")+show(word)+"@"+to_string(t);seen[word]=true;}
   }
  }
  byenv<<m<<','<<d<<','<<key<<','<<pattern<<','<<clear<<','<<history<<'\n';
 }
 for(int t=1;t<=T;t++){
  int maps=0,perms=0,fix=0,n=0,sep3=0,sep4=0;
  for(int c=0;c<256;c++){
   auto q=totals[t][c];if(!q.n)continue;
   maps++;n+=q.n;
   bool p=perm(c);perms+=p;
   if(p&&!(c&3)){fix++;sep3+=q.out3;sep4+=q.out4;}
   stats<<m<<','<<d<<','<<t<<','<<show(c)<<','<<p<<','<<q.n<<','<<q.n3<<','<<q.out3<<','<<q.out4<<','<<q.first<<','<<q.ex3<<','<<q.ex4<<'\n';
  }
  assert(n==65536);
  runs<<m<<','<<d<<','<<t<<','<<maps<<','<<perms<<','<<fix<<','<<sep3<<','<<sep4<<'\n';
 }
 cout<<"m="<<m<<" dir="<<d<<" roundtrips="<<verified<<"\n";delete[] totals;
}
int main(){
 stats<<"m,dir,t,map,bijective,count,without3,clean123,clean0123,example,ex123,ex0123\n";
 runs<<"m,dir,t,distinct,bijective,perm_fix0,clean123,clean0123\n";
 byenv<<"m,dir,key,template,without3,first_maps\n";
 run<1,1>();run<-1,1>();run<1,2>();run<-1,2>();
}
