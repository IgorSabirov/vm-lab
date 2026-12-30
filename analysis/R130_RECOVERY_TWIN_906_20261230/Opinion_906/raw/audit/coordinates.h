// Exact census by six labelled particle coordinates. No hash comparisons.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstring>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <vector>
using namespace std;
constexpr int H=96;
struct State {
 int len, x[6], c[6]; // A0,A1,A2,B0,B1,B2
 bool same(const State& s)const{
  if(len!=s.len)return false;
  for(int i=0;i<6;i++)if(c[i]!=s.c[i] || (x[i]-x[0]+len)%len != (s.x[i]-s.x[0]+len)%len)return false;
  return true;
 }
 void L(int dir){
  for(int i=0;i<6;i++){
   int start=i<3?3:0;
   bool both=x[i]==x[start]||x[i]==x[start+1]||x[i]==x[start+2];
   if(both)c[i]=1+(c[i]+dir+2)%3;
   else if(c[i]!=3)c[i]=3-c[i];
  }
 }
 void Q(int dir){
  for(int i=0;i<3;i++){
   x[i]-=dir;
   if(x[i]==len)x[i]=0;
   if(x[i]<0)x[i]+=len;
  }
 }
 int step(int dir){
  if(dir<0){L(-1);Q(-1);}
  int mask=0, delta=0;
  int inc[6]={}, split[3], merge[3], ns=0,nm=0;
  bool single[6]={true,true,true,true,true,true};
  for(int i=0;i<3;i++)for(int j=3;j<6;j++)if(x[i]==x[j]){
   single[i]=single[j]=false;
   int a=c[i],b=c[j];
   if(i==2 && a>=2 && (b&1))mask|=1;
   if(a==1 && b==3)mask|=2;
   if(a==3 && b==1)mask|=4;
   if(i==0 && !(a==b && a==(dir==1?2:1)))mask|=1<<j;
   if(a==b && a!=3){
    split[ns++]=x[i];
    inc[a==1?j:i]++;
   }
  }
  for(int i=0;i<3;i++)if(single[i]&&c[i]!=3)
   for(int j=3;j<6;j++)if(single[j] && c[i]==c[j]){
    int u=c[i]==1?i:j,v=c[i]==1?j:i;
    if((x[u]+1)%len==x[v]){
     if(i==0 && c[i]==(dir==1?2:1))mask|=1<<j;
     // Remove the right cell of a joining pair. For a wrap, index -1
     // becomes the final vertex in the new ring.
     merge[nm++]=x[v];
    }
   }
  delta=ns-nm;
  if(ns||nm){
   for(int i=0;i<6;i++){
    for(int k=0;k<ns;k++)inc[i]+=x[i]>split[k];
    for(int k=0;k<nm;k++)inc[i]-=x[i]>=merge[k];
    x[i]+=inc[i];
    if(x[i]<0)x[i]+=len+delta;
   }
   len+=delta;
  }
  if(dir>0){Q(1);L(1);}
  return mask | ((3+dir*delta)<<6);
 }
 string word()const{
  int m[10]={};
  for(int i=0;i<6;i++)m[x[i]]|=((c[i]&1)+2*(c[i]&2))<<(i>=3);
  string s;
  for(int i=0;i<len;i++)s+="0123456789ABCDEF"[m[i]];
  return s;
 }
};
