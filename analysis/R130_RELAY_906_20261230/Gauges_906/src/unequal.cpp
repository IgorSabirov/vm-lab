// Independent validation. No particle colour arithmetic or crossing code:
// hex vertex masks carry the A tag in bits 4,5. B tags do not enter the reading.
#include <bits/stdc++.h>
using namespace std;
constexpr int H=32;
using bytecode=unsigned char;
struct Ring {
 int n;bytecode z[150];
 static int m(int a){return a&15;}
 static int mix(int a,int b){return (a&53)|(b&10);}
 int obs()const{
  int y=0;static const int q[3]={156,637,1924};
  for(int j=0;j<n;++j){
    int v=z[j];if(!(v&5))continue;
    int a=(v&1)+((v>>1)&2),b=((v>>1)&1)+((v>>2)&2),i=v>>4;
    y|=((q[i]>>(4*(a-1)+b))&1)<<i;
  }
  return y;
 }
 static int layer(int a,bool plus){
  int v=m(a),t=(v>>2)|((v&3)<<2);
  if((v&10)&&(v&5))t^=v&(plus?12:3);
  return (a&48)+t;
 }
 void topology(){
  bytecode b[150]; int l=0;
  auto pair=[](int a,int b){return (m(a)==1&&m(b)==2)||(m(a)==8&&m(b)==4);};
  for(int j=0;j<n;j++){
   int a=z[j],q=z[j==n-1?0:j+1],r=z[j==0?n-1:j-1];
   if(m(a)==3){b[l++]=a-2;b[l++]=2;}
   else if(m(a)==12){b[l++]=8;b[l++]=a-8;}
   else if(pair(a,q))b[l++]=a|q;
   else if(!pair(r,a))b[l++]=a;
  }
  n=l;assert(n<149);memcpy(z,b,n);
 }
 void forward(){
  topology();
  int t=z[0];for(int j=0;j<n;j++)z[j]=layer(mix(j+1<n?z[j+1]:t,z[j]),true);
 }
 void backward(){
   for(int j=0;j<n;j++)z[j]=layer(z[j],false);
   int t=z[n-1];for(int j=n-1;j>=0;j--)z[j]=mix(j?z[j-1]:t,z[j]);
   topology();
 }
};
using Code=array<bytecode,H>;
int main(){
 ofstream out("out/unequal.csv");
 out<<"N,mode,starts,classes,unique,last_change\n";
 for(int n=3;n<=9;n++){
   int classes[4]={},unique[4]={},last[4]={},count=0;
   for(int i=1;i<n;i++)for(int j=i+1;j<n;j++)for(int k=0;k<n;k++)for(int l=k+1;l<n;l++)for(int m=l+1;m<n;m++){
    Code p[729],q[729];array<unsigned short,22> b[2][729];
    for(int t=0;t<729;++t){
       ++count; Ring x{},y{};x.n=n;int v=t;
       auto next=[&](){int d=v%3;v/=3;return int("145"[d]-'0');};
       x.z[0]=next();x.z[i]=next()+16;x.z[j]=next()+32;
       x.z[k]|=next()*2;x.z[l]|=next()*2;x.z[m]|=next()*2;
       y=x;
       for(int r=0;r<H;r++){
         p[t][r]=x.obs();x.forward();
         y.backward();q[t][r]=y.obs();
       }
       for(int r=0;r<22;r++){
         b[0][t][r]=64*p[t][r]+q[t][r];
         b[1][t][r]=64*p[t][r+1]+q[t][r];
       }
    }
    auto check=[&](auto& entries,int mode){
      sort(begin(entries),end(entries));
      for(int a=0,b;a<729;a=b){
       for(b=a+1;b<729&&entries[b]==entries[a];b++);
       ++classes[mode];if(b==a+1)++unique[mode];
       if(b<729){
        int d=0;while(entries[b][d]==entries[a][d])++d;
        last[mode]=max(last[mode],1+d);
       }
      }
    };
    check(p,0);check(q,1);check(b[0],2);check(b[1],3);
   }
   for(int k=0;k<4;k++)out<<n<<","<<k<<","<<count<<","<<classes[k]<<","<<unique[k]<<","<<last[k]<<"\n";
   out.flush();
 }
}
