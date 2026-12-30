// Second enumeration. Work on a circular list of masks instead of an angular distance.
#include <algorithm>
#include <cassert>
#include <iostream>
#include <fstream>
#include <set>
#include <string>
#include <vector>
using namespace std;
struct Ring{int n;unsigned char w[10];};
struct Law{unsigned char p[16];};
int event(Ring x,int s){
 for(int i=0;i<x.n;i++){
  int m=x.w[i],b=x.w[(i+1)%x.n];
  if((m&5)&&(m&10)&&m!=(s==1?12:3))return m;
  if((s==1&&m==8&&b==4)||(s==-1&&m==1&&b==2))return m+b;
 }
 return 0;
}
Ring tick(Ring x,const Law &law,int s){
 Ring y{};int n=x.n;
 for(int i=0;i<n;i++){
   int c=x.w[i],q=x.w[(i+1)%n],p=x.w[(i+n-1)%n];
   if(c==3){y.w[y.n++]=1;y.w[y.n++]=2;}
   else if(c==12){y.w[y.n++]=8;y.w[y.n++]=4;}
   else if((c==1&&q==2)||(c==8&&q==4))y.w[y.n++]=c+q;
   else if((c!=2||p!=1)&&(c!=4||p!=8))y.w[y.n++]=c;
 }
 if(s<0)for(int k=0;k<y.n;k++)y.w[k]=law.p[y.w[k]];
 Ring z{};z.n=y.n;
 for(int k=0;k<z.n;k++){
    z.w[k]=(y.w[k]&10)|(y.w[(k+z.n+s)%z.n]&5);
    if(s>0)z.w[k]=law.p[z.w[k]];
 }
 return z;
}
vector<Ring> probes[2];
bool pass(const Law&law,int s,int maxg=3){
 unsigned char prior[4][8]={};
 for(auto &x:probes[s>0]){
    int fst=event(x,s);Ring y=x;
    for(int g=1;g<=maxg;g++){
       y=tick(y,law,s);
       int snd=event(y,s);if(!snd)continue;
       for(int u=0;u<2;u++){
         int k=(u<<2)|(((fst>>(2+u))&1)<<1)|((snd>>(2+u))&1);
         int a=(fst>>u)&5;
         if(prior[g][k]&&prior[g][k]!=a)return false;
         prior[g][k]=a;
       }
       break;
    }
 }
 return true;
}
string show(Law t){string a;for(int m:t.p)a+="0123456789ABCDEF"[m];return a;}
int main(int argc,char**argv){
 assert(argc==2);
 for(int s:{1,-1})for(int n=1;n<=4;n++)for(unsigned char a:{1,4,5})for(unsigned char b:{2,8,10})for(int j=0;j<n;j++){
    Ring k{};k.n=n;k.w[0]=a;k.w[j]|=b;
    if(event(k,s))probes[s>0].push_back(k);
 }
 vector<int> a={1,4,5},b={2,8,10},c={3,6,7,9,11,12,13,14,15},u=a,v=b,w=c;
 set<string> keep;int num=0,ps=0,ms=0,pre=0;
 do{
   Law f{},r{};for(int i=0;i<9;i++)f.p[c[i]]=w[i];
   do{do{
      for(int j=0;j<3;j++){f.p[a[j]]=u[j];f.p[b[j]]=v[j];}
      for(int j=0;j<16;j++)r.p[f.p[j]]=j;
      bool p=pass(f,1),m=pass(r,-1);
      ps+=p;ms+=m;num++;
      if(p&&m)keep.insert(show(f));
      if(pass(f,1,2)&&pass(r,-1,2))pre++;
   }while(next_permutation(v.begin(),v.end()));
   }while(next_permutation(u.begin(),u.end()));
 }while(next_permutation(w.begin(),w.end()));
 cout<<"count "<<num<<" plus "<<ps<<" minus "<<ms<<" both_g12 "<<pre<<" both_g123 "<<keep.size()<<endl;
 ifstream f(string(argv[1])+"/direct.csv");string l;getline(f,l);set<string> expected;
 while(getline(f,l))expected.insert(l.substr(0,16));
 assert(keep==expected && num==13063680 && ps==1176 && ms==417);
}
