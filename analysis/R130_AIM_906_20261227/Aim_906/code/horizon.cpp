// Scan for closed return to one of two input sites. No target value specified.
// Direct simulation of the full torus, no minimum-image cutoff.
#include <cstdint>
#include <array>
#include <iostream>
#include <algorithm>
#include <vector>
#include <string>
#include <cassert>
#include <fstream>
using namespace std;
using U=uint64_t;
struct Z{U p,x;int at(int i)const{return ((p>>i)&1)+2*((x>>i)&1);}
 void put(int i,int c){U h=1ull<<i;p=(p&~h)|((c&1)?h:0);x=(x&~h)|((c&2)?h:0);}
};
using Four=array<Z,4>;
int L,m,n;
U firstCol,lastCol,all;
void init(int l){L=l;n=L*L;firstCol=0;all=~0ull>>(64-n);for(int i=0;i<l;i++) firstCol|=1ull<<(i*l);lastCol=firstCol<<(l-1);}
inline U up(U x){return (x>>L)|((x<<(n-L))&all);}
inline U dn(U x){return ((x<<L)&all)|(x>>(n-L));}
inline U step(Z&z){
 U x=z.x,a=up(x),b=dn(x),c=((x&~firstCol)>>1)|((x&firstCol)<<(L-1)),d=((x&~lastCol)<<1)|((x&lastCol)>>(L-1));
 U w=c|d,lo=a^b^c^d,hi=(a&b)^(c&d)^((a^b)&(c^d));
 U f=(m==1?(lo&~hi):(lo^hi))&~(up(w)|dn(w));
 z.x=z.p^f;z.p=x;return f;
}
constexpr int H=8,K=6;
bool sym(int w){return w==6||w==9;}
U code(Z z){return z.p<<25|z.x;}
string text(Z z){string a;for(int i=0;i<25;i++)a+='0'+z.at(i);return a;}
Z move1(Z z,int d){if(d<0)swap(z.p,z.x);step(z);if(d<0)swap(z.p,z.x);return z;}
int main(int argc,char**argv){
 assert(argc==2);init(5);m=2;string dir=argv[1];
 ofstream report(dir+"/period.csv"),base(dir+"/source.csv");
 report<<"u,v,stage,kick,period,first_hit,first_leave,after8,after16,count0,count1,count2,count3\n";
 base<<"u,v,period,nearest_blank,nearest_blank_no3,number_contexts,natural_relation_and_output,source_blank,source_blank_no3\n";
 string g="0u00000002v21202";int r=1,q=12,h=2;
 for(int u:{1,2})for(int v:{1,2}){
  Z a{0,0};
  for(int j=0;j<16;j++)a.put((j/4)*5+j%4,g[j]=='u'?u:(g[j]=='v'?v:g[j]-48));
  int target=(v==1?2:0);
  Z b=a;for(int j=0;j<8;j++)step(b);assert(b.at(r)==target);
  for(int stage:{0,8})for(int c=-1;c<=3;c++){
   Z st=stage==0?a:b;if(c>=0)st.put(r,c);
   Z z=st;
   long long n=0,hit=-1,loss=-1,blank=-1,noN=-1,S=0,all=0;
   long long freq[4]={};string rec;
   Z zs=st;for(int j=1;j<=16;j++){step(zs);if(j%8==0)rec+=48+zs.at(r);}
   do{
    freq[z.at(r)]++;Z nx=move1(z,1);assert(code(move1(nx,-1))==code(z));
    ++n;z=nx;assert(n<=200000000);
    if(z.at(r)==target&&hit==-1)hit=n;
    if(z.at(r)!=target&&loss==-1)loss=n;
   }while(code(z)!=code(st));
   report<<u<<","<<v<<","<<stage<<","<<c<<","<<n<<","<<hit<<","<<loss<<","<<rec[0]<<","<<rec[1];
   for(long long k:freq)report<<","<<k;report<<endl;
   if(stage==0&&c==-1){
    string first="",alt="";
    for(long long j=1;j<=n;j++){
     z=move1(z,-1);
     if(!z.at(r)&&!z.at(q)&&!z.at(h)){
      if(blank<0){blank=j;first=text(z);}
      if(!(z.p&z.x)&&noN<0){noN=j;alt=text(z);}
     }
     int y=z.at(r),k=z.at(q);
     if((y==1||y==2)&&(k==1||k==2)&&!(z.p&z.x)){
       S++;bool ok=true;
       for(int i:{1,2})for(int w:{1,2}){
          auto v0=z;v0.put(r,i);v0.put(q,w);
          for(int e=1;e<=8;e++){
           U F=step(v0);
           if(e==6&&((v0.at(h)==3)!=(i==w)))ok=false;
           if(e==8&&(v0.at(r)!=(w==1?2:0)||((F>>r)&1)!=(i!=w)))ok=false;
          }
       }
       all+=ok;
     }
    }
    base<<u<<","<<v<<","<<n<<","<<blank<<","<<noN<<","<<S<<","<<all<<","<<first<<","<<alt<<endl;
   }
  }
 }
}
