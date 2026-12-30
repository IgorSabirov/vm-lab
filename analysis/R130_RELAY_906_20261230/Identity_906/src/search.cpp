// Matcher for a short centred fragment. Input: 154 chronological (D,Y2,E02) readings.
#include "model.h"
const int H=77;
int main(){
 int seq[2*H];for(int k=0;k<2*H;++k){
   int d,y,e;if(!(cin>>d>>y>>e)||abs(d)>3||y<0||y>1||e<0||e>1)return 2;
   seq[k]=4*d+2*y+e;
 }
 int cnt=0;
 for(int n=3;n<=6;n++)for(int a=0;a<1<<n;a++)for(int b=0;b<1<<n;b++){
    if(!(a&1)||__builtin_popcount(a)!=3||__builtin_popcount(b)!=3)continue;
    for(int z=0;z<729;z++){
      State x;x.n=n;int v=z,i=0,j=0;
      auto colour=[&](){int u=v%3;v/=3;return 1+u;};
      for(int k=0;k<n;k++)x.x[k]={a>>k&1?colour()+4*i++:0,b>>k&1?colour()+4*j++:0};
      State p,q;p.n=q.n=n;copy(x.x,x.x+n,p.x);copy(x.x,x.x+n,q.x);
      int alive=7;
      for(int t=0;t<H&&alive;t++){
        for(int s:{1,-1}){
         State&y=s==1?p:q;int l=y.n;auto r=y.step(s);
         int wanted=seq[s==1?H+t:H-1-t];int base=4*s*(y.n-l)+((r.y&4)>>1);
         for(int d=0;d<3;d++)if(base+((r.e>>(2-d))&1)!=wanted)alive&=~(1<<d);
         if(!alive)break;
        }
      }
      for(int d=0;d<3;d++)if(alive>>d&1){cout<<x.word()<<" "<<d<<"\n";cnt++;}
    }
 }
 if(!cnt)return 3;
}
