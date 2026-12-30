#pragma once
#include <bits/stdc++.h>
using namespace std;
using W=string;
using L=array<int,16>;
int A(int i){return (i&1)+((i&4)>>1);}
int B(int i){return A(i>>1);}
int v(int a,int b){return (a&1)+2*(a&2)+2*(b&1)+4*(b&2);}
int sw(int i){return ((i&5)<<1)|((i&10)>>1);}
W readword(string z){W w;for(char x:z)w+=char(x>='A'?x-'A'+10:x-'0');return w;}
string hx(const W&w){string s;for(int i:w)s+="0123456789ABCDEF"[i];return s;}
string code(const L&p){W w;for(int j:p)w+=char(j);return hx(w);}
L rule(string z){assert(z.size()==16);L p;auto w=readword(z);copy(w.begin(),w.end(),p.begin());return p;}
L identity16(){L p;iota(p.begin(),p.end(),0);return p;}
L inv(L p){L u;for(int i=0;i<16;i++)u[p[i]]=i;return u;}
bool sym(const L&p){for(int x=0;x<16;x++)if(sw(p[x])!=p[sw(x)])return false;return true;}
int cost(const L&p){int m=0;for(int i=0;i<16;i++)m+=i!=p[i];return m;}
bool merge(int a,int b){return (a==1&&b==2)||(a==8&&b==4);}
W interact(const W&w){
 int n=w.size(),k=merge(w.back(),w.front())?n-1:0;W y;y.reserve(n+4);
 for(int j=0;j<n;j++){
   int a=w[k];if(++k==n)k=0;int b=w[k];
   if(a==3){y+=char(1);y+=char(2);}else if(a==12){y+=char(8);y+=char(4);}
   else if(merge(a,b)){y+=char(a|b);if(++k==n)k=0;j++;}
   else y+=char(a);
 }return y;
}
W Q(const W&w,int s){
 W u=w;int n=w.size();int a=s>0?10:5;
 for(int i=0;i<n;i++)u[i]=(w[i]&a)|(w[i+1==n?0:i+1]&(15-a));
 return u;
}
W color(W w,const L&p){for(char &c:w)c=p[(int)c];return w;}
W step(const W&w,const L&p,int s){return s==1?color(Q(interact(w),1),p):interact(Q(color(w,p),-1));}
W rotmin(const W&w){W z=w;for(int i=1;i<(int)w.size();i++)z=min(z,w.substr(i)+w.substr(0,i));return z;}
W mirror(W w){reverse(w.begin(),w.end());for(auto&x:w)x=sw(x);return w;}
W canon(const W&w){return min(rotmin(w),rotmin(mirror(w)));}
W geometry(W w){for(auto&x:w)x=int(!!(x&5))+2*int(!!(x&10));return canon(w);}
const int P[]={2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109,113,127};
using Val=array<int,31>;
Val fp[128]={};
void init(){for(int n=1;n<128;n++){
 int r=n;for(int i=0;i<31;i++)while(r%P[i]==0){fp[n][i]+=n;r/=P[i];}
 assert(r==1);}}
int nj(const W&w,int d,int*c){
 int n=w.size(),k=d%n;
 for(int i=0;i<n;i++){
   c[(w[i]&10)|(w[k]&5)]++;if(++k==n)k=0;
 }return n;
}
struct Pro{
 int n;Val marg;
 Pro(const W&w){n=w.size();assert(n<128);
 int ca[4]={},cb[4]={};for(int x:w){ca[A(x)]++;cb[B(x)]++;}
 marg=fp[n];
 for(int i=0;i<31&&P[i]<=n;i++)for(int j=0;j<4;j++)marg[i]-=fp[ca[j]][i]+fp[cb[j]][i];}
 Val at(const W&w,int d)const{
    int c[16]={};nj(w,d,c);Val z=marg;
    for(int y:c)if(y>1)for(int i=0;i<31&&P[i]<=y;i++)z[i]+=fp[y][i];
    return z;
 }
};
template<class F> void rules(F fun){
 L p=identity16();array<int,3>a={1,4,5},b={2,8,10},aa=a,bb=b;
 array<int,9> c={3,6,7,9,11,12,13,14,15},cc=c;
 do{do{
   for(int i=0;i<3;i++){p[a[i]]=aa[i];p[b[i]]=bb[i];}
   do{for(int i=0;i<9;i++)p[c[i]]=cc[i];fun(p);}while(next_permutation(cc.begin(),cc.end()));
 }while(next_permutation(bb.begin(),bb.end()));}while(next_permutation(aa.begin(),aa.end()));
}
