// Exhaustive paired interventions on G. Each byte stores a mask and the two slot numbers.
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <vector>
#include <sstream>
#include <string>
#include <fstream>
#include <omp.h>
using namespace std;
using BYTE=unsigned char;
constexpr int A=5,B=10,AM=A|48,BM=B|192;
BYTE tab[2][256];
using Ring=basic_string<BYTE>;
struct Event {
 int passage=0,co=0,act=0;
 void pass(int a,int b){passage |= 1<<(((a>>4)&3)*4+(b>>6));}
 int j()const{return __builtin_popcount(passage);}
 int macro()const{return act*16+4*co+j();}
};
Ring parse(const string &w){
 Ring z;int a=0,b=0;
 for(char c:w){
  int m=isdigit(c)?c-'0':c-'A'+10;
  z.push_back(m|((m&A)?a++<<4:0)|((m&B)?b++<<6:0));}
 assert(a<=3&&b<=3&&a*b);return z;
}
void move_LQ(Ring &z,bool fw){
 if(fw){
  BYTE a=z[0]&AM;
  for(int i=0;i+1<(int)z.size();i++) z[i]=tab[1][(z[i]&BM)|(z[i+1]&AM)];
  z.back()=tab[1][(z.back()&BM)|a];
 }else{
  BYTE last=tab[0][z.back()]&AM;
  for(auto &v:z){BYTE c=tab[0][v];v=(c&BM)|last;last=c&AM;}
 }
}
inline bool ismerge(int a,int b){return (a==1&&b==2)||(a==8&&b==4);}
Event step(Ring &z,Ring &u,int s){
 if(s<0)move_LQ(z,false);
 int L=z.size(),i=ismerge(z.back()&15,z[0]&15)?L-1:0,n=L;
 u.clear(); Event e;
 while(n>0){
  BYTE v=z[i], t=z[i==L-1?0:i+1]; int m=v&15,h=t&15;
  if((m&A)&&(m&B)){
   e.co++;
   if(m!=(s>0?12:3)) e.pass(v,v);
  }
  if(m==3){u+=BYTE(v&AM);u+=BYTE(v&BM);e.act+=1;}
  else if(m==12){u+=BYTE(v&BM);u+=BYTE(v&AM);e.act+=4;}
  else if(ismerge(m,h)){
   u+=BYTE(v|t); e.act+=m==1?16:64;
   if(m==(s>0?8:1))e.pass(v|t,v|t);
   ++i; --n;
  }else u+=v;
  if(++i>=L)i-=L;
  --n;
 }
 if(s>0)move_LQ(u,true);
 z.swap(u);return e;
}
struct Shape {
 int n,x[6]={}; // positions relative to B0
 Shape(const Ring &z,int p):n(z.size()){
  for(int i=0;i<n;i++)if(z[i]){
   if(z[i]&A)x[(z[i]>>4)&3]=i;
   if(z[i]&B)x[p+(z[i]>>6)]=i;
  }
  int u=x[p];for(int i=0;i<2*p;i++){x[i]-=u;if(x[i]<0)x[i]+=n;}
 }
 bool matches(const Shape &v,int p,int a,int b)const{
  if(n!=v.n)return false;
  int t=v.x[p+b];
  for(int k=0;k<2*p;k++){
   int y=v.x[(k<p?0:p)+(k+(k<p?a:b))%p]-t;
   if(y<0)y+=n;
   if(x[k]!=y)return false;
  }return true;
 }
 int equal(const Shape &v,int p)const{
  if(n!=v.n)return 0;
  if(matches(v,p,0,0))return 2;
  for(int a=0;a<p;a++)for(int b=0;b<p;b++)if(matches(v,p,a,b))return 1;
  return 0;
 }
};
struct Obs{
 int first=-1,last=-1,run=0,peak=0;
 void push(bool ok,int i){
  if(!ok){if(first<0)first=i;last=i;run=0;}
  else if(first>=0)peak=max(peak,++run);
 }
 void print(ostream &o){o<<','<<first<<','<<last<<','<<peak;}
};
struct Input {string w,v;int p;};
string pair_test(const Input &in,int s,int H){
 Ring x=parse(in.w),y=parse(in.v),u,v;
 int p=in.p; Obs shape,org,tag,clock,len; int acts=0,passes=0;
 ostringstream out;
 out<<in.w<<','<<in.v<<','<<p<<','<<s;
 for(int i=0;i<H;i++){
  int g=x.size()==y.size()?Shape(x,p).equal(Shape(y,p),p):0;
  bool l=x.size()==y.size();
  Event a=step(x,u,s),b=step(y,v,s);
  bool m=a.macro()==b.macro();
  len.push(l,i);shape.push(g,i);org.push(g&&m,i);
  tag.push(g==2&&m&&a.passage==b.passage,i);clock.push(m,i);
  if(i>=H/2){acts+=(a.act!=0);passes+=a.j();}
  if(i==63||i==127||i==255){
   for(auto r:{len,clock,shape,org,tag})r.print(out);
  }
 }
 out<<','<<x.size()<<','<<y.size()<<','<<acts<<','<<passes<<'\n';return out.str();
}
int main(int argc,char**argv){
 assert(argc==4);bool coupled=string(argv[3])=="G";
 for(int d=0;d<=1;d++)for(int i=0;i<256;i++){
  int m=i&15,r=(m>>2)|((m&3)<<2);
  if((m&A)&&(m&B)&&coupled)r^=m&(d?12:3);
  tab[d][i]=(i&240)|r;
 }
 ifstream f(argv[1]);ofstream out(argv[2]);Input x;vector<Input> a;
 while(f>>x.w>>x.v>>x.p)a.push_back(x);
 assert(a.size());vector<string> results(a.size());
 out<<"word,kick,p,sign";
 for(int h:{64,128,256})for(string w:{"length","clock","shape","org","tag"})for(string k:{"first","last","best"})out<<','<<w<<h<<'_'<<k;
 out<<",Lref,Lkick,active_steps_2nd,passages_2nd\n";
 #pragma omp parallel for schedule(dynamic,32)
 for(int i=0;i<(int)a.size();i++){
   results[i]=pair_test(a[i],1,256)+pair_test(a[i],-1,256);
 }
 for(auto& t:results)out<<t;
 cerr<<a.size()<<" swaps, "<<2*a.size()<<" paired rays\n";
}
