#include <bits/stdc++.h>
using namespace std;
using bytecode=unsigned char;
const int H=96;
struct Ring {
 int n;bytecode z[320];
 static int m(int a){return a&15;}
 static int mix(int a,int b){return (a&53)|(b&202);}
 static int layer(int a,bool plus){
   int v=m(a),t=(v>>2)|((v&3)<<2);
   if((v&10)&&(v&5))t^=v&(plus?12:3);
   return (a&240)+t;
 }
 void topology(){
  bytecode b[320]; int l=0;
  auto pair=[](int a,int b){return(m(a)==1&&m(b)==2)||(m(a)==8&&m(b)==4);};
  for(int j=0;j<n;j++){
   int a=z[j],q=z[j==n-1?0:j+1],r=z[j==0?n-1:j-1];
   if(m(a)==3){b[l++]=a&53;b[l++]=a&202;}
   else if(m(a)==12){b[l++]=a&202;b[l++]=a&53;}
   else if(pair(a,q))b[l++]=a|q;
   else if(!pair(r,a))b[l++]=a;
  }
  n=l;assert(n<315);memcpy(z,b,n);
 }
 void forward(){
  topology();int t=z[0];
  for(int j=0;j<n;j++)z[j]=layer(mix(j+1<n?z[j+1]:t,z[j]),true);
 }
 void backward(){
  for(int j=0;j<n;j++)z[j]=layer(z[j],false);
  int t=z[n-1];for(int j=n-1;j>=0;j--)z[j]=mix(j?z[j-1]:t,z[j]);
  topology();
 }
 bool same(const Ring&other)const{
   if(n!=other.n)return false;
   for(int i=0;i<n;i++)if(z[i]==other.z[0]){
    for(int j=0;j<n;j++)if(z[(i+j)%n]!=other.z[j])return false;
    return true;
   }return false;
 }
 int signal()const{
  int r=0;
  for(int j=0;j<n;j++){
   int a=z[j];if(!(a&5))continue;
   if((a&48)==32&&(a&6)==6)r|=8;
   if(a&48)continue;
   if((a&10)&&m(a)!=12)r|=1<<(a>>6);
   else if(m(a)==4){int q=z[j==0?n-1:j-1];if(m(q)==8)r|=1<<(q>>6);}
  }
  return r;
 }
};
struct Test{string w;int b,p;array<bytecode,2*H> rec;};
int main(){
 vector<Test> data;data.reserve(597051);
 for(int n=3;n<=6;n++){
  for(int a=0;a<(1<<n);a++)for(int b=0;b<(1<<n);b++){
   if(!(a&1)||__builtin_popcount(a)!=3||__builtin_popcount(b)!=3)continue;
   for(int z=0;z<729;z++){
    int v=z,i=0,j=0;Ring x{};x.n=n;
    string w;
    for(int k=0;k<n;k++){
     if((a>>k)&1){x.z[k]|=("145"[v%3]-'0')+(16*i++);v/=3;}
     if((b>>k)&1){x.z[k]|=2*("145"[v%3]-'0')+(64*j++);v/=3;}
     w+="0123456789ABCDEF"[x.z[k]&15];
    }
    Ring u=x,g=x;int p=0;Test rec[3];
    for(int j=0;j<H;j++){
      int a=u.signal(),m=u.n,n=g.n;u.forward();g.backward();int b=g.signal();
      if(!p&&u.same(x)){p=j+1;assert(g.same(x));}
      for(int i=0;i<3;i++){
        rec[i].rec[2*j]=4*(u.n-m+3)+((a&8)>>2)+(a>>(2-i)&1);
        rec[i].rec[2*j+1]=4*(n-g.n+3)+((b&8)>>2)+(b>>(2-i)&1);
      }
    }
    for(int i=0;i<3;i++){rec[i].w=w;rec[i].b=i;rec[i].p=p;data.push_back(move(rec[i]));}
   }
  }
 }
 ofstream out("out/independent.csv");
 out<<"channel,h,classes,unique,not_returned_unique,not_returned_maxclass\n";
 for(int mode:{0,1,2,3,4,5,6,7}){
   vector<pair<string,int>> v;v.reserve(data.size());
   for(int i=0;i<(int)data.size();i++){
     string s(2*H,0);auto&r=data[i];
     for(int j=0;j<2*H;j++){
       int k=r.rec[j],d=k/4-3;
       switch(mode){
        case 0:s[j]=k;break;
        case 1:s[j]=k&30;break;
        case 2:s[j]=k&29;break;
        case 3:s[j]=k&3;break;
        case 4:s[j]=4*(d!=0)+(k&3);break;
        case 5:s[j]=4*(d>0)+(k&3);break;
        case 6:s[j]=4*(d<0)+(k&3);break;
        case 7:s[j]=4*(abs(d)%2)+(k&3);break;
       }
     }
     v.emplace_back(move(s),i);
   }
   sort(v.begin(),v.end());
   for(int h:{8,76,77,96}){
     int u=0,c=0,y=0,l=0;
     for(int i=0,j;i<(int)v.size();i=j){
       j=i+1;bool active=!data[v[i].second].p;
       for(;j<(int)v.size()&&memcmp(v[i].first.data(),v[j].first.data(),2*h)==0;j++)active|=!data[v[j].second].p;
       c++;if(j==i+1){u++;if(active)y++;}if(active)l=max(l,j-i);
       if(!mode&&h==77&&j>i+1){
        auto&x=data[v[i].second];
        for(int k=i+1;k<j;k++){
          auto&t=data[v[k].second];assert(x.p&&t.p);
          // Equality at every signed time follows by checking a full common period.
          for(int z=0;z<lcm(x.p,t.p);z++)assert(x.rec[2*(z%x.p)]==t.rec[2*(z%t.p)]);
        }
       }
       if(mode==1&&h==77&&active){
         assert(j==i+3);
         for(int k=i;k<j;k++)assert(data[v[k].second].w==data[v[i].second].w&&!data[v[k].second].p);
       }
     }
     out<<array<string,8>{"DYE","DY","DE","YE","nonzero","positive","negative","parity"}[mode]<<","<<h<<","<<c<<","<<u<<","<<y<<","<<l<<"\n";out.flush();
   }
 }
}
