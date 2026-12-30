// Sweep all 3^12 colour assignments in each of four fixed geometries.
// Coordinates from readout.csv are relative to B0. No colour is copied from the observed state.
#include <array>
#include <map>
#include <iostream>
#include <vector>
#include <sstream>
#include <cassert>
#include <string>
using namespace std;
using V=array<int,12>;
struct Place{int a=-1,b=-1;};
int hexm(Place p,V& col){
 auto bit=[](int c){return (c&1)+2*(c&2);};
 return (p.a<0?0:bit(col[p.a]))+(p.b<0?0:2*bit(col[p.b]));
}
int main(){
 string line; getline(cin,line);
 cout<<"centres,time,eA4,eB1,contexts,example_colours\n";
 while(getline(cin,line)){
  vector<string> a; string field;istringstream ss(line);
  while(getline(ss,field,','))a.push_back(field);
  int n=stoi(a[3]),s=stoi(a[1])>0?1:-1;
  V x,col;istringstream inp(a.back());vector<Place> orig(n);
  for(int i=0;i<12;++i){inp>>x[i];if(i<6)orig[x[i]].a=i;else orig[x[i]].b=i;}
  map<int,int> cnt;map<int,string>eg;
  for(int r=0;r<531441;++r){
   int value=r;for(auto&v:col){v=value%3+1;value/=3;}
   bool ea=false,eb=false;
   if(s<0){ea=orig[x[4]].b!=-1;eb=orig[x[7]].a!=-1;}
   else{
    int m[16];for(int i=0;i<n;i++)m[i]=hexm(orig[i],col);
    auto join=[](int v,int w){return(v==1&&w==2)||(v==8&&w==4);};
    Place y[32];int h=0;
    for(int i=0;i<n;i++){
     int j=(i+1)%n;Place p=orig[i],q=orig[j];
     if(join(m[(i+n-1)%n],m[i]))continue;
     if(m[i]==3){y[h++]={p.a,-1};y[h++]={-1,p.b};}
     else if(m[i]==12){y[h++]={-1,p.b};y[h++]={p.a,-1};}
     else if(join(m[i],m[j]))y[h++]={p.a>=0?p.a:q.a,p.b>=0?p.b:q.b};
     else y[h++]=p;
    }
    for(int i=0;i<h;i++){if(y[i].a==4)ea=y[(i+h-1)%h].b!=-1;if(y[i].b==7)eb=y[(i+1)%h].a!=-1;}
   }
   int event=ea*2+eb;cnt[event]++;
   if(!eg.count(event))for(int c:col)eg[event]+=char('0'+c);
  }
  for(auto&[key,num]:cnt)cout<<a[0]<<","<<a[1]<<","<<key/2<<","<<key%2<<","<<num<<","<<eg[key]<<"\n";
 }
}
