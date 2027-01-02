#pragma once
#include <iostream>
#include <algorithm>
#include <array>
#include <cmath>
#include <set>
#include <unordered_map>
#include <fstream>
#include <vector>
#include <cassert>
#include <random>
#include <numeric>
#include <iomanip>
#include <cstring>
#include <cstdint>
#include <optional>
#include <charconv>
#include <string_view>
#include <unordered_set>
using namespace std;
using Modes=array<double,6>;
// Packed positions are addresses only. Breaking the address guard aborts the run.
constexpr int Y=1024,Z=Y*Y,MID=512*Y+512;
constexpr int pack(int x,int y,int z){return z*Z+y*Y+x+MID;}
int X(int p){return p%Y-512;} int Yc(int p){return p/Y%Y-512;}int Ht(int p){return p/Z;}
constexpr array<int,12> nn={1+Y,-1-Y,1-Y,Y-1,1+Z,-1-Z,1-Z,Z-1,Y+Z,-Y-Z,Y-Z,Z-Y};
#ifndef SPACING
#define SPACING 1
#endif
const array<int,7> roots=[](){array<int,7> positions={pack(12,0,0),pack(7,9,0),pack(-3,11,0),pack(-10,4,0),pack(-10,-4,0),pack(-3,-11,0),pack(7,-9,0)};for(int &p:positions)p=pack(SPACING*X(p),SPACING*Yc(p),0);return positions;}();
struct Shape {
 double C[7][6],omega[6]; double speed;
 Shape(double v):speed(v){
  for(int m=0;m<6;m++){
   double phase=2*acos(-1.)*(1+m/2)/7;
   omega[m]=2*sin(phase/2);
   auto u=[&](int i){return sqrt(2./7)*(m%2?sin(i*phase):cos(i*phase));};
   for(int i=0;i<7;i++)C[i][m]=(u(i+1)-u(i))/sqrt(2*omega[m]);
  }
 }
 Modes operator()(int p)const{
  Modes z{};
  for(int j=0;j<7;j++){
   double x=X(p)-X(roots[j]),y=Yc(p)-Yc(roots[j]),h=Ht(p);
   double r=sqrt((x*x+y*y+h*h)*.5)/speed;
   for(int k=0;k<6;k+=2){double t=r*omega[k];double w=t?sin(t)/t:1;
    z[k]+=C[j][k]*w;z[k+1]+=C[j][k+1]*w;}
  }
  return z;
 }
};
struct Bond{int p,i;};
struct Cell{int g=-1,mark=0;bool anchor=false,ready=false;int slot[12]{};Modes phi{};};
struct Trial{
 int id,step=0,first=-1,atMass=-1,n=0,stamp=0;
 int a[7]{},b[7]{},f[7]{},touch[7],pairs[7][7]{},paircount=0;
 Shape field;
 unordered_map<int,Cell> grid;
 vector<Bond> surface[7];
 set<int> sites[7];
 vector<int> pool;
 ofstream events;
 Trial(int run,double speed,string path):id(run),field(speed),events(path){
  grid.reserve(18000);fill(touch,touch+7,-1);
  for(int g=0;g<7;g++){
   add(roots[g],g,true);
   for(int l:nn)if(roots[g]+l>=0)add(roots[g]+l,g,true);
  }
  assert(n==63&&first<0);
 }
 int who(int p)const{auto i=grid.find(p);return i==grid.end()?-1:i->second.g;}
 const Modes& shape(int p){
  auto&c=grid[p];if(!c.ready){c.phi=field(p);c.ready=true;}return c.phi;
 }
 int coord(int p,int g)const{int m=0;for(int l:nn)m+=who(p+l)==g;return m;}
 void put(int p,int i,int g){auto& s=surface[g];grid.at(p).slot[i]=s.size();s.push_back({p,i});}
 void pop(int p,int i,int g){
  auto& s=surface[g];int j=grid.at(p).slot[i];assert(s.at(j).p==p&&s[j].i==i);
  Bond w=s.back();s[j]=w;grid.at(w.p).slot[w.i]=j;s.pop_back();
 }
 void record(int p,int g,int op){
  if(events)events<<id<<','<<step<<','<<g<<','<<op<<','<<X(p)<<','<<Yc(p)<<','<<Ht(p)<<'\n';
 }
 void add(int p,int g,bool anchor=false){
  assert(p>=0&&abs(X(p))<500&&abs(Yc(p))<500&&Ht(p)<1000&&who(p)==-1);
  auto &u=grid[p];u.g=g;u.anchor=anchor;sites[g].insert(p);n++;if(!anchor)a[g]++;
  for(int i=0;i<12;i++){
   int t=p+nn[i];if(t<0)continue;
   int h=who(t);
   if(h==-1)put(p,i,g);
   else{
    pop(t,i^1,h);
    if(h!=g){
     if(first<0){first=step;atMass=n;}
     if(touch[h]<0)touch[h]=step;
     if(touch[g]<0)touch[g]=step;
     if(!pairs[h][g])pairs[h][g]=pairs[g][h]=1,paircount++;
    }
   }
  }
  record(p,g,anchor?0:1);
 }
 void removeOne(int p,int g,bool fragment){
  Cell &c=grid.at(p);assert(!c.anchor&&c.g==g);
  for(int i=0;i<12;i++){
   int t=p+nn[i];if(t<0)continue;int h=who(t);
   if(h==-1)pop(p,i,g);else put(t,i^1,h);
  }
  c.g=-1;sites[g].erase(p);n--;
  if(fragment)f[g]++;else b[g]++;record(p,g,-1);
 }
 // Remove fragments only if dissolution disconnects them from the permanent nucleus.
 void dissolve(int p,int g){
  removeOne(p,g,false);int around[12],m=0;
  for(int l:nn)if(who(p+l)==g)around[m++]=p+l;
  if(m<2)return;
  pool.clear();++stamp;pool.push_back(around[0]);grid.at(around[0]).mark=stamp;
  int todo=m-1;
  for(size_t k=0;k<pool.size()&&todo;k++){
   for(int l:nn){
    int t=pool[k]+l; auto v=grid.find(t);
    if(v!=grid.end()&&v->second.g==g&&v->second.mark!=stamp){
     v->second.mark=stamp;pool.push_back(t);
     for(int i=1;i<m;i++)if(t==around[i])todo--;
    }
   }
  }
  if(!todo)return;
  ++stamp;pool.clear();pool.push_back(roots[g]);grid.at(roots[g]).mark=stamp;
  for(size_t k=0;k<pool.size();k++)for(int l:nn){
   int t=pool[k]+l;auto v=grid.find(t);
   if(v!=grid.end()&&v->second.g==g&&v->second.mark!=stamp){pool.push_back(t);v->second.mark=stamp;}
  }
  vector<int> lost;for(int t:sites[g])if(grid.at(t).mark!=stamp)lost.push_back(t);
  for(int t:lost)removeOne(t,g,true);
 }
};
