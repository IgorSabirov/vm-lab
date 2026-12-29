// Isolated 3x3 block or periodic 3x3 torus. Classify all unary maps.
// Table index = two nine-bit planes. Old film in low bits.
#include <algorithm>
#include <array>
#include <vector>
#include <fstream>
#include <iostream>
#include <cstdint>
#include <cassert>
#include <string>
using namespace std;
int site(int z,int i){return ((z>>i)&1)+2*((z>>(i+9))&1);}
int f(int x,int m,bool periodic){
 int w=0;
 for(int j=0;j<9;j++){
  int a=0,b=0;
  for(int dx=-1;dx<=1;dx++)for(int dy=-1;dy<=1;dy++)if(dx||dy){
   int X=j%3+dx,Y=j/3+dy;
   if(!periodic&&(min(X,Y)<0||max(X,Y)>2))continue;
   int k=(X+3)%3+3*((Y+3)%3);
   if(dx*dy)b+=x>>k&1;else a+=x>>k&1;
  }
  if(!b&&a>0&&a<=m)w|=1<<j;
 }
 return w;
}
string show(int c){string s;for(int i=0;i<4;i++,c/=4)s+=char('0'+(c&3));return s;}
string grid(int z){
 string w;for(int i=0;i<9;i++)w+=i==4?'*':'0'+site(z,i);return w;
}
constexpr int N=1<<18,M=(1<<4)+(1<<13),T=1024;
ofstream agg("block.csv"),multi("block_multi.csv");
void run(bool torus,int mode,int d){
 int fun[512];for(int k=0;k<512;k++)fun[k]=f(k,mode,torus);
 vector<int> F(N),B(N),L(N);
 for(int z=0;z<N;z++){
  F[z]=(z>>9)|(((z&511)^fun[z>>9])<<9);
  B[z]=((z&511)<<9)^((z>>9)^fun[z&511]);
  L[z]=site(z,4);
 }
 for(int z=0;z<N;z++)assert(B[F[z]]==z&&F[B[z]]==z);
 if(d<0)F.swap(B);
 array<bool,256> ok{};
 for(int k=0;k<256;k++){auto a=show(k);sort(a.begin(),a.end());ok[k]=!(k&3)&&a=="0123";}
 struct S{long long total=0,c3=0,c4=0,reset=0,free=0;int t=0,e=0;};
 S stat[256];int zcount=0;
 for(int z=0;z<N;z++)if(!(z&M)){
  int a=z,b=z+16,c=z+8192,h=z+M;
  auto g=grid(z);bool blank=g.find('3')==string::npos;zcount++;
  string history;int first[256]={};int kcount=0;
  for(int t=1;t<=T;t++){
   a=F[a];b=F[b];c=F[c];h=F[h];int w=L[a]+(L[b]<<2)+(L[c]<<4)+(L[h]<<6);
   auto& s=stat[w];s.total++;
   if(!ok[w]||((b^c)&~M)||((c^h)&~M))continue;
   s.c3++;if((a^b)&~M)continue;
   s.c4++;s.free+=blank;s.reset+=(a==z);
   if(!s.t||t<s.t){s.t=t;s.e=z;}
   if(!first[w]){history+=(history.empty()?"":" ")+show(w)+"@"+to_string(t);first[w]=t;kcount++;}
  }
  if(kcount>=2)multi<<torus<<','<<mode<<','<<d<<','<<g<<','<<blank<<','<<history<<'\n';
 }
 assert(zcount==65536);
 for(int w=0;w<256;w++)if(stat[w].total){
  auto s=stat[w];agg<<torus<<','<<mode<<','<<d<<','<<show(w)<<','<<s.total<<','<<s.c3<<','<<s.c4<<','<<s.reset<<','<<s.free<<','<<s.t<<','<<(s.t?grid(s.e):"")<<'\n';
 }
 cout<<"periodic="<<torus<<" mode="<<mode<<" sign="<<d<<endl;
}
int main(){
 agg<<"periodic,m,dir,map,count,clean123,clean0123,reset,without3clean,first,template\n";
 multi<<"periodic,m,dir,template,no3,first_clean\n";
 for(bool torus:{false,true})for(int m:{1,2})for(int d:{1,-1})run(torus,m,d);
}
