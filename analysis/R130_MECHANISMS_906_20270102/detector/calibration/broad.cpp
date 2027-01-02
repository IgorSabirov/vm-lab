/* Broad screen. All 16^6 upper words above 101112, both signs.
   Split and join indices are the first input cells of the rewrite.
   The pre-D command in reverse is read after inverse transport. */
#include <cstdint>
#include <cassert>
#include <array>
#include <iostream>
#include <fstream>
#include <string>
#include <map>
#include <algorithm>
using namespace std;
struct State { int n; uint8_t g[64],w[64]; };
const int p[16]={0,9,1,3,4,13,2,7,8,6,5,11,12,14,10,15};
int tables[2][16],L[2][16];const char H[]="0123456789ABCDEF";
string hexs(const uint8_t *a,int n){string s;for(int i=0;i<n;i++)s+=H[a[i]];return s;}
inline bool K(int x){return (x&3)==3;}
void step(State &a,int s,int &o,int &e){
 State b; b.n=0; int n=a.n;
 if(s<0){
  int g=L[0][a.g[n-1]],w=a.w[n-1];
  for(int j=0;j<n;j++){
   int u=L[0][a.g[j]],v=a.w[j];a.g[j]=(u&10)|(g&5);a.w[j]=(v&10)|(w&5);g=u;w=v;
  }
 }
 // The catalyst set remains fixed throughout an impact.
 for(int i=0;i<n;i++){
   int d=(int(K(a.w[i?i-1:n-1]))-int(K(a.w[i+1<n?i+1:0])))*s;
   if(d)a.w[i]=tables[d>0][a.w[i]];
 }
 o=e=0;
 for(int i=0;i<n;i++){
  int j=i+1<n?i+1:0,k=i?i-1:n-1;
  int u=a.w[i]?-1:a.g[i],v=a.w[j]?-1:a.g[j],r=a.w[k]?-1:a.g[k];
  if(u==3||u==12){
    if(i==(s>0?1:2))o=u==3?1:2;
    if(i==(s>0?0:3))e=u==3?1:2;
    b.g[b.n]=u==3?1:8;b.w[b.n++]=0;b.g[b.n]=u==3?2:4;b.w[b.n++]=0;
  }else if((u==1&&v==2)||(u==8&&v==4)){
    b.g[b.n]=u+v;b.w[b.n++]=0;
  }else if(!((r==1&&u==2)||(r==8&&u==4))){
    b.g[b.n]=a.g[i];b.w[b.n++]=a.w[i];
  }
 }
 n=b.n;a.n=n;assert(n<=48);
 for(int i=0;i<n;i++){
  int j=i+1<n?i+1:0;
  a.g[i]=s>0?L[1][(b.g[i]&10)|(b.g[j]&5)]:b.g[i];
  a.w[i]=s>0?((b.w[i]&10)|(b.w[j]&5)):b.w[i];
 }
}
int main(int argc,char**argv){
 assert(argc>=2);
 for(int i=0;i<16;i++){
   tables[1][i]=p[i];tables[0][p[i]]=i;
   for(int a:{0,1})L[a][i]=((i>>2)|((i&3)<<2))^(((i&5)&&(i&10))?(i&(a?12:3)):0);
 }
 ofstream audit(string(argv[1])+"/sample.csv");audit<<"s,g,tau,sign,read,lower\n";
 ofstream file(string(argv[1])+"/broad.csv");
 file<<"s,split1,alt2,tau,sign,read,N,upper_example,lower_example\n";
 for(int s:{1,-1}){
  uint64_t counts[3][3][14][3][4]={};string ex[3][3][14][3][4],low[3][3][14][3][4];
  for(int k=0;k<(1<<24);k++){
   State a; a.n=6;int v=k;
   for(int j=5;j>=0;j--){a.g[j]=v&15;v>>=4;a.w[j]=j==1?0:j==5?2:1;}
   int q=0,r=0,h=0,y=2,t=1;
   for(;t<=12;t++){
    int o,e;step(a,s,o,e);
    if(t==1)q=o;
    if(t==2)r=e;
    for(int i=0;i<a.n;i++)if(K(a.w[i])){
      int c=a.w[i+1<a.n?i+1:0];
      if(c==9||c==13||c==6||c==14){
       if(h){y=3;break;}
       h=c&1?1:-1;y=1-(a.w[(i-3*h+a.n*3)%a.n]&1);
      }
    }
    if(h)break;
   }
   if(((uint32_t(k)*2654435761u)&0xffffffu)<2048){
     string g;int x=k;for(int j=0;j<6;j++){g=H[x&15]+g;x>>=4;}
     audit<<s<<','<<g<<','<<t<<','<<h<<','<<y<<','<<hexs(a.w,a.n)<<'\n';
   }
   auto &b=counts[q][r][t][h+1][y];
   if(!b++){
     string g;int x=k;for(int j=0;j<6;j++){g=H[x&15]+g;x>>=4;}
     ex[q][r][t][h+1][y]=g;low[q][r][t][h+1][y]=hexs(a.w,a.n);
   }
  }
  for(int q=0;q<3;q++)for(int r=0;r<3;r++)for(int t=1;t<=13;t++)for(int h=0;h<3;h++)for(int y=0;y<4;y++)if(counts[q][r][t][h][y])
    file<<s<<','<<q<<','<<r<<','<<t<<','<<h-1<<','<<y<<','<<counts[q][r][t][h][y]<<','<<ex[q][r][t][h][y]<<','<<low[q][r][t][h][y]<<'\n';
  file.flush();
 }
}
