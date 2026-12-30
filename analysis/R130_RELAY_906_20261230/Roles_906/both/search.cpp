#include <bits/stdc++.h>
using namespace std;
// A and B tags plus colour. Initial labelling fixed in cyclic order.
struct Cell{int a,b;};
int c(int v){return v&3;}
int mask(Cell v){return (v.a&1)+2*(v.a&2)+2*(v.b&1)+4*(v.b&2);}
int act(int a,bool h,int s){
 if(!a)return 0;
 int d=c(a);
 return a-d+(h?1+(d+(s<0))%3:(d==3?3:3-d));
}
int link(Cell u,Cell v){
 if(!u.b&&!v.a&&c(u.a)==1&&c(v.b)==1)return 1;
 if(!u.a&&!v.b&&c(u.b)==2&&c(v.a)==2)return 2;
 return 0;
}
struct Record{
 int e[9]{},roles[4]{},acts[4][9]{},all[9]{};
 void process(int i,int ty,bool E){
   if(ty>=0)roles[ty]|=1<<i,acts[ty][i]++;
   if(E)e[i]++,all[i]+=ty>=0;
 }
 int unique(int ty)const{int y=roles[ty];return y&&!(y&(y-1))?__builtin_ctz(y):-1;}
 bool exact(int ty)const{int i=unique(ty);return i>=0 && e[i]==acts[ty][i];}
};
struct State{
 int n;Cell x[2048];
 string word()const{string w;for(int i=0;i<n;++i)w+="0123456789ABCDEF"[mask(x[i])];return w;}
 void shift(int s){
   int a=x[s<0?n-1:0].a;
   if(s<0)for(int i=n-1;i>=0;--i)x[i].a=i?x[i-1].a:a;
   else for(int i=0;i<n;++i)x[i].a=i+1<n?x[i+1].a:a;
 }
 void L(int s){for(int i=0;i<n;i++){auto&t=x[i];bool h=t.a&&t.b;t={act(t.a,h,s),act(t.b,h,s)};}}
 void step(int s,Record&r,bool take){
  if(s<0){L(-1);shift(-1);}
  Cell w[2048];int m=0,k=link(x[n-1],x[0])?n-1:0;
  for(int i=0;i<n;++i){
    Cell u=x[k];if(++k==n)k=0;
    int l=link(u,x[k]);
    if(l){u.a+=x[k].a;u.b+=x[k].b;++i;if(++k==n)k=0;}
    int a=c(u.a),b=c(u.b);
    bool split=!l&&a&&a==b&&a!=3;
    if(take&&a&&b){
      int id=3*(u.a>>2)+(u.b>>2);
      
      int ty=split?a-1:l?l+1:-1;
      r.process(id,ty,l?l==(s>0?2:1):!(a==b&&a==(s>0?2:1)));
    }
    if(split){w[m+(a==2)]={u.a,0};w[m+(a==1)]={0,u.b};m+=2;}
    else w[m++]=u;
  }
  n=m;assert(n<2040);copy(w,w+n,x);if(s>0){shift(1);L(1);}
 }
};
int main(int argc,char** argv){
 int t0=argc>1?atoi(argv[1]):80,t1=argc>2?atoi(argv[2]):192;
 assert(0<t0&&t0<t1&&t1<650);
 ofstream cand("cand"+to_string(t1)+".csv"), stats("stats"+to_string(t1)+".csv");
 stats<<"N,words,exact_plus,exact_minus,exact_same,exact_conjugate,some_same,some_conjugate,missing\n";
 cand<<"word,same,exact,conjugate_L,conjugate_C,exact_L,exact_C,Lplus,Lminus,Emin,starts\n";
 for(int n=3;n<=6;n++){
 int u[8]{};
 for(int i=1;i<n;i++)for(int j=i+1;j<n;j++)for(int k=0;k<n;k++)for(int l=k+1;l<n;l++)for(int m=l+1;m<n;m++){
  for(int t=0;t<729;t++){
    State z;z.n=n;fill(z.x,z.x+n,Cell{0,0});int v=t;
    auto c1=[&](){int a=v%3;v/=3;return a+1;};
    z.x[0].a=c1();z.x[i].a=4+c1();z.x[j].a=8+c1();z.x[k].b=c1();z.x[l].b=4+c1();z.x[m].b=8+c1();
    Record r[2];int N[2];int emin=5000;u[0]++;
    for(int h:{0,1}){
      State x;x.n=n;copy(z.x,z.x+n,x.x);
      for(int d=0;d<t1;d++)x.step(1-2*h,r[h],d>=t0);
      N[h]=x.n;
      emin=min(emin,*min_element(r[h].e,r[h].e+9));
    }
    if(!emin){u[7]++;continue;}
    bool f=r[0].exact(0)||r[0].exact(3),g=r[1].exact(1)||r[1].exact(2);u[1]+=f;u[2]+=g;
    int exact=0,same=0;int conj[2]{},conjE[2]{};
    for(int h=0;h<4;h++)for(int v=0;v<4;v++){
      int p=r[0].unique(h);if(p<0||p!=r[1].unique(v))continue;
      same|=1<<(4*h+v);
      bool isE=(h==0||h==3)&&(v==1||v==2)&&r[0].exact(h)&&r[1].exact(v);
      if(isE)exact|=1<<(4*h+v);
      if((h^v)==2){
          conj[h&1]|=1<<p;if(isE)conjE[h&1]|=1<<p;
      }
    }
    u[3]+=!!exact;u[4]+=!!(conjE[0]||conjE[1]);u[5]+=!!same;u[6]+=!!(conj[0]||conj[1]);
    if(same)cand<<z.word()<<","<<same<<","<<exact<<","<<conj[0]<<","<<conj[1]<<","<<conjE[0]<<","<<conjE[1]<<","<<N[0]<<","<<N[1]<<","<<emin<<","<<t0<<"\n";
  }
 }
 stats<<n;for(int a:u)stats<<","<<a;stats<<"\n";stats.flush();cand.flush();}
}
