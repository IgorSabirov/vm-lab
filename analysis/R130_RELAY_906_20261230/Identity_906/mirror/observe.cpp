#include "model.h"
const int H=32;
using U=uint64_t;
struct Rec{string w; int period=0; U fx[3]{},e[9]{},D[3]{}; int len[2]{};};
vector<Rec> rows;
void collect(){
rows.reserve(199017);
for(int n=3;n<=6;n++){
 for(int i=1;i<n;i++)for(int j=i+1;j<n;j++)for(int k=0;k<n;k++)for(int l=k+1;l<n;l++)for(int m=l+1;m<n;m++){
  for(int t=0;t<729;t++){
   State z;z.n=n;fill(z.x,z.x+n,State::V{0,0});int v=t;
   auto c=[&](){int r=v%3;v/=3;return r+1;};
   z.x[0].a=c();z.x[i].a=4+c();z.x[j].a=8+c();z.x[k].b=c();z.x[l].b=4+c();z.x[m].b=8+c();
   Rec r;r.w=z.word();
   for(int s:{1,-1}){
    State x;x.n=n;copy(z.x,z.x+n,x.x);
    for(int u=0;u<H;u++){
     State::Log q;
     int len=x.n;if(s<0)q=x.step(s);
     U b=1ULL<<(2*u+(s<0));
     int num=0;for(int a=0;a<x.n;a++){
       auto p=x.x[a];
       num+=((p.a&3)==3)+((p.b&3)==3);
     }
     for(int j=0;j<3;j++)if(num>>j&1)r.fx[j]|=b;
     if(s>0)q=x.step(s);
     int lt=x.n-len+3;
     for(int j=0;j<3;j++)if(lt>>j&1)r.D[j]|=b;
     if(s>0&&!r.period&&x.same(z))r.period=u+1;
     for(int j=0;j<9;j++)if(q.e>>j&1)r.e[j]|=b;
    }
    r.len[s<0]=x.n;
   }
   rows.push_back(r);
  }
 }
}
}
int main(){
 collect();
 assert(rows.size()==199017);
 ofstream f("limits.csv");f<<"target,ij,mask,length_known,ray,h_full_if_reached,count32,candidates32\n";
 for(auto&w:rows)if(w.w=="F409A"||w.w=="608F5"||w.w=="5608F"||w.w=="9AF40"||w.w=="409AF"||w.w=="F5608"){
  for(int sensor:{2,1,0,3,4,5,6,7,8})for(int avail:{7,3,5,6})for(int known:{0,1})for(int ray:{0,1,-1}){
   int h=0,m=0;string c;
   for(auto&r:rows)if(!known||r.w.size()==w.w.size()){
    U diff=0;
    if(avail&1)for(int j=0;j<3;j++)diff|=w.D[j]^r.D[j];
    if(avail&2)for(int j=0;j<3;j++)diff|=w.fx[j]^r.fx[j];
    if(avail&4)diff|=w.e[sensor]^r.e[sensor];
    if(ray)diff&=ray==1?0x5555555555555555ULL:0xaaaaaaaaaaaaaaaaULL;
    if(diff)h=max(h,1+__builtin_ctzll(diff)/2);
    else {m++;c+=r.w+" ";}
   }
   f<<w.w<<","<<sensor/3<<sensor%3<<","<<avail<<","<<known<<","<<ray<<","<<(m==1?to_string(h):"")<<","<<m<<","<<c<<"\n";
  }
 }
}
