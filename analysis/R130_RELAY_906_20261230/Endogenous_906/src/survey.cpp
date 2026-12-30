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
struct Record {
 int latest=-1;int prev[9]{},cnt[9]{},lastchange=-1,events=0,prefix[9]{},last[9]{};
 int action[9]{},any=0,flash=0,late=0,steps=0;
 void cross(int t,int i,int co){
   if(i<3 && prev[i] && (prev[i]>>2)!=(co>>2))latest=t;
   if(prev[i]&&prev[i]!=co)lastchange=t;
   if(!cnt[i])prefix[i]=co;
   prev[i]=co;cnt[i]++;last[i]=t;
   events++;
 }
 void physical(int t,int bits){
   if(bits){
      steps++;
      if(!(bits&(bits-1)))flash++;
      any|=bits;
      if(t>=64)late|=bits;
   }
 }
};
struct State{
 int n;Cell x[10000];
 string word()const{string w;for(int i=0;i<n;++i)w+="0123456789ABCDEF"[mask(x[i])];return w;}
 void shift(int s){
   int a=x[s<0?n-1:0].a;
   if(s<0)for(int i=n-1;i>=0;--i)x[i].a=i?x[i-1].a:a;
   else for(int i=0;i<n;++i)x[i].a=i+1<n?x[i+1].a:a;
 }
 void L(int s){for(int i=0;i<n;i++){auto&t=x[i];bool h=t.a&&t.b;t={act(t.a,h,s),act(t.b,h,s)};}}
 void step(int s,Record&r,int t){
  if(s<0){L(-1);shift(-1);}
  Cell w[10000];int m=0,k=link(x[n-1],x[0])?n-1:0,flags=0;
  for(int i=0;i<n;++i){
    Cell u=x[k];if(++k==n)k=0;
    int l=link(u,x[k]);
    if(l){u.a+=x[k].a;u.b+=x[k].b;++i;if(++k==n)k=0;}
    int a=c(u.a),b=c(u.b);
    bool split=!l&&a&&a==b&&a!=3;
    if(a&&b){
      int id=3*(u.a>>2)+(u.b>>2);
      if(split||l)flags|=1<<id;
      if(l?l==(s>0?2:1):!(a==b&&a==(s>0?2:1)))r.cross(t,id,4*a+b);
    }
    if(split){w[m+(a==2)]={u.a,0};w[m+(a==1)]={0,u.b};m+=2;}
    else w[m++]=u;
  }
  r.physical(t,flags);n=m;assert(n<9990);copy(w,w+n,x);if(s>0){shift(1);L(1);}
 }
};
bool latin(int *p){
 for(int i=0;i<3;i++){
  int a=0,b=0;
  for(int j=0;j<3;j++){a|=1<<(p[3*i+j]>>2);b|=1<<(p[3*j+i]&3);}
  if(a!=14||b!=14)return false;
 }
 return true;
}
bool one(const Record&r) {
 int x=0;for(int j=0;j<3;j++)x |= 1<<(r.prev[j]>>2);
 return x==14;
}
void testOffsets(const State& z,int s){
 State ref;ref.n=z.n;copy(z.x,z.x+z.n,ref.x);
 Record control;ref.step(s,control,0);
 auto tag=[](int x,int b){return x ? ((x/4+b)%3)*4+c(x):0;};
 for(int b=0;b<3;b++){
    State x;x.n=z.n;copy(z.x,z.x+z.n,x.x);
    for(int k=0;k<z.n;k++)x.x[k].b=tag(x.x[k].b,b);
    Record tmp;x.step(s,tmp,0);assert(x.n==ref.n);
    for(int k=0;k<x.n;k++)assert(x.x[k].a==ref.x[k].a&&x.x[k].b==tag(ref.x[k].b,b));
    for(int i=0;i<9;i++){
       int j=i-i%3+(i+b)%3;
       assert(control.prev[i]==tmp.prev[j] && ((control.any>>i)&1)==((tmp.any>>j)&1));
    }
 }
}
int main(){
 ofstream single("out/single.csv");
 single<<"word,sign,all6,L,mask,acols\n";
 int controls=0;

 ofstream data("out/survey.csv"),cand("out/locks.csv");
 data<<"N,sign,words,no_action,unique_first,several_first,perfect_from_first,perfect_late,late_only,late_only_if_first_not_latin,not_enough\n";
 cand<<"word,sign,first_latin,first_colours,last_colours,last_change,all_actors,late_actors,events,L_at128\n";
 for(int n=3;n<=6;n++){
 int cnt[2][9]{};
 for(int i=1;i<n;i++)for(int j=i+1;j<n;j++)for(int k=0;k<n;k++)for(int l=k+1;l<n;l++)for(int m=l+1;m<n;m++){
  for(int t=0;t<729;t++){
    State z;z.n=n;fill(z.x,z.x+n,Cell{0,0});int v=t;
    auto c1=[&](){int a=v%3;v/=3;return a+1;};
    z.x[0].a=c1();z.x[i].a=4+c1();z.x[j].a=8+c1();z.x[k].b=c1();z.x[l].b=4+c1();z.x[m].b=8+c1();
    for(int s:{1,-1}){
      testOffsets(z,s);controls+=3;State x;x.n=n;copy(z.x,z.x+n,x.x);Record r;auto&u=cnt[s<0];u[0]++;
      int first=0;
      for(int d=0;d<128;d++){x.step(s,r,d);if(!first)first=r.any;}
      u[!first?1:(first&(first-1))?3:2]++;
      if(*min_element(r.cnt,r.cnt+9)<3 || *min_element(r.last,r.last+9)<64){u[8]++;continue;}
      bool initial=latin(r.prefix),final=latin(r.prev);
      if(one(r)&&r.latest<64){
        single<<z.word()<<","<<s<<","<<int(final&&r.lastchange<64)<<","<<x.n<<","<<r.late<<",";
        for(int b=0;b<3;b++)single<<(r.prev[b]>>2);
        single<<"\n";
      }
      if(final&&r.lastchange<0)u[4]++;
      if(final&&r.lastchange<64){
       u[5]++;u[6]+=r.lastchange>=0;u[7]+=!initial;
       cand<<z.word()<<","<<s<<","<<initial<<",";
       for(auto y:r.prefix)cand<<"0123456789ABCDEF"[y];
       cand<<",";for(auto y:r.prev)cand<<"0123456789ABCDEF"[y];
       cand<<","<<r.lastchange<<","<<r.any<<","<<r.late<<","<<r.events<<","<<x.n<<"\n";
      }
    }
  }
 }
 for(int s:{1,-1}){data<<n<<","<<s;for(int x:cnt[s<0])data<<","<<x;data<<"\n";}data.flush();cand.flush();
 }
 assert(controls==1194102);
 cout<<controls<<" labelled step checks"<<endl;return 0;
}
