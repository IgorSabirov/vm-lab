// Canonical post-L sections. Input uses only JointWrites_906/synch/witness_pair.csv.
// The control routine receives a measured drive template and the live alternate word.
// Comparison against a particular reference occurs *after* action selection.
#include <algorithm>
#include <array>
#include <complex>
#include <cmath>
#include <iomanip>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <vector>
#include <tuple>
using namespace std;
using W=basic_string<unsigned char>;
const string digits="0123456789ABCDEF";
constexpr int P=72;
using Tape=array<int,P>;
struct Patch{int at,mask,sub;};
int enc[2][16];
constexpr int F[]={0,4,0,0,1,5}, CW[]={0,4,0,0,5,1}, CCW[]={0,5,0,0,1,4};
string hexw(const W& w){string out;for(auto a:w) out+=digits.at(a);return out;}
W dec(const string& s){W w;for(auto a:s){assert(digits.find(a)!=string::npos);w+=digits.find(a);}return w;}
void prepare(){
  for(int dir:{-1,1})for(int m=0;m<16;m++){
    const int *lut=(m&5)&&(m&10)?(dir>0?CW:CCW):F;
    enc[dir>0][m]=lut[m&5]+2*lut[(m>>1)&5];
  }
}
void turn(W& w,int dir,vector<Patch>* v=nullptr){
  for(int j=0;j<int(w.size());j++){
    int c=w[j],b=enc[dir>0][c];
    if(v&&(c&5)&&(c&10)) for(int bit=1;bit<3;bit++){
      int p=bit*5;
      if(((c&p)==p)!=((b&p)==p)){assert((b&p)!=bit*F[(c&p)/bit]);v->push_back({j,p,bit*F[(c&p)/bit]});}
    }
    w[j]=b;
  }
}
void shift(W& w,int dir){
  int n=w.size(),a=dir>0?0:n-1,last=n-1-a,first=w[a]&5;
  for(;a!=last;a+=dir) w[a]=(w[a]&10)|(w[a+dir]&5);
  w[last]=(w[last]&10)|first;
}
struct Obs{W action;int e=0,d=0;};
Obs rewrite(W& w,int dir){
  int n=w.size();Obs o;o.action.resize(n);
  for(int i=0;i<n;i++){
    int j=(i+1==n?0:i+1);
    o.action[i]=w[i]==3?1:w[i]==12?2:w[i]==1&&w[j]==2?3:w[i]==8&&w[j]==4?4:0;
  }
  W t;t.reserve(n+8);
  int cut=o.action.back()>2?n-1:0;
  for(int l=0;l<n;l++){
    int j=cut+l;if(j>=n)j-=n;
    switch(o.action[j]){
      case 1:t+=1;t+=2;o.e+=dir>0;break;
      case 2:t+=8;t+=4;o.e+=dir<0;break;
      case 3:t+=3;l++;o.e+=dir<0;break;
      case 4:t+=12;l++;o.e+=dir>0;break;
      default:t+=w[j];o.e+=bool((w[j]&5)&&(w[j]&10));break;
    }
  }
  o.d=dir*(int(t.size())-n);
  w=move(t);return o;
}
Obs arc(W& w,int s){
  if(s<0)shift(w,s);
  Obs o=rewrite(w,s);if(s>0)shift(w,s);return o;
}
Obs undo(W& w,int s){
  turn(w,-s);if(s>0)shift(w,-1);
  Obs o=rewrite(w,-s);if(s<0)shift(w,1);return o;
}
bool rot(const W&x,const W&y){return x.size()==y.size()&&(x+x).find(y)!=W::npos;}
W canon(const W&x){ W y=x,xx=x+x; for(int j=1;j<int(x.size());++j)if(xx.compare(j,x.size(),y)<0)y=xx.substr(j,x.size());return y;}
bool natural(const W&x){if(x.size()!=24)return false;for(int u:x)if(u&&u!=5&&u!=10)return false;return true;}
void apply(W&w,Patch a){w[a.at]=(w[a.at]&~a.mask)|a.sub;}
struct TapePair{Tape d,e;};
struct Orbit{array<W,P> state;TapePair tape;};
Orbit orbit(W a,int s){
  Orbit t;
  for(int h=0;h<P;h++){
    t.state[h]=a;
    Obs o=arc(a,s);t.tape.d[h]=o.d;t.tape.e[h]=o.e;turn(a,s);
    W inv=a;Obs b=undo(inv,s);
    assert(b.d==o.d&&b.e==o.e&&rot(inv,t.state[h]));
  }
  assert(rot(a,t.state[0]));return t;
}
struct Record{
 int t, gap;
 Patch a,b;
 W first,second,post2;
 string code;
};
struct Set{
 map<W,Record> actions;
 long plans=0;
 void add(const W&x,const Record&rec){plans++;actions.emplace(x,rec);}
};
struct Test{
 long attempted=0;
 Set drive,both,pure,onlyE,ePure,strict;
};
string instruction(const W&w,Patch a){
 return string(1,a.mask==5?'A':'B')+digits.at(w[a.at]);
}
// Try the two writes in an earlier observed pass. Replay the postulated
// pristine past with the *inverse* law. No live future or target word.
Test plan(W current,int s,const TapePair&cal){
  Test test;
  for(int t=1;t<=P;t++){
    W pre=current;arc(pre,s);pre=canon(pre);
    W out=pre;vector<Patch> one;turn(out,s,&one);current=out;
    for(Patch a:one){
      W u=out,v=out;apply(v,a);bool sameI=true;
      for(int g=1;g<P;g++){
        auto r=arc(u,s),q=arc(v,s);if(r.e!=q.e)break;
        assert(r.e==q.e);sameI=sameI&&(r.action==q.action);
        W second=canon(v);
        W post=second;vector<Patch> two;turn(post,s,&two);
        for(Patch b:two){
          test.attempted++;
          W z=post;apply(z,b);W org=z,origin;
          bool eok=true,dok=true,visited=false;int h=0;
          for(; h<P; h++){
            int idx=(t+g+P-1-h)%P;
            auto p=undo(z,s);
            if(p.d!=cal.d[idx])dok=false;
            if(p.e!=cal.e[idx])eok=false;
            if(!dok&&!eok)break;
            if(natural(z))visited=true;
            if(idx==0)origin=canon(z);
          }
          if(h<P||!rot(org,z))continue;
          assert(!origin.empty());
          Record rec={t,g,a,b,pre,second,org,to_string(t)+":"+instruction(pre,a)+":"+to_string(g)+":"+instruction(second,b)};
          if(dok)test.drive.add(origin,rec);
          if(eok)test.onlyE.add(origin,rec);
          if(eok&&visited)test.ePure.add(origin,rec);
          if(eok&&dok){
            test.both.add(origin,rec);
            if(visited)test.pure.add(origin,rec);
            if(sameI)test.strict.add(origin,rec);
          }
        }
        turn(u,s);turn(v,s);
      }
    }
  }
  return test;
}
string tape(const Tape&x,int h){string z;for(int j=0;j<P;j++)z+=char('4'+x[(j+h)%P]);return z;}
using C=complex<long double>;
struct Field{
 C z=0,R,B;
 Field(int s):R(exp(C(0,-s))),B((R-C(1,0))*0.5L){}
 int update(int d){
   auto old=z;z=R*z+B*(long double)d;
   auto recovered=(z-R*old)/B;int k=int(round(real(recovered)));
   assert(k==d&&abs(recovered-C(k,0))<1e-12L);
   return k;
 }
};
// Recover the naturally preceding cycle. Only sensor tapes are retained.
TapePair calibrate(W x,int s){
  TapePair a;
  W seed=x;
  for(int j=P-1;j>=0;j--){
     auto o=undo(x,s);a.d[j]=o.d;a.e[j]=o.e;
  }
  assert(rot(seed,x));
  Field sensor(s);
  for(int i=0;i<P;i++)a.d[i]=sensor.update(a.d[i]);
  return a;
}
struct Run{
 int trigger=-1,delay=-1,gap=-1,restore=-1,clock=-1;
 string script="-",descriptors="-";int local=0,asymm=0;
 long double left=-1;
};
bool asymmetric(const W&x){
 return (x+x).find(x,1)==x.size();
}
int localcount(const W&w,Patch a){
 return count(w.begin(),w.end(),w[a.at]);
}
// Controller gets past drive/clock and a live snapshot. The checker below
// gets an unmodified trajectory. Its values never enter pair selection.
Run play(const Orbit&X,const Orbit&Y,int s,int h, const Set&choice){
 Run res;res.trigger=h;
 if(h<0||choice.actions.size()!=1)return res;
 const Record& c=choice.actions.begin()->second;
 res.delay=c.t;res.gap=c.gap;res.script=c.code;res.restore=1;res.clock=1;
 res.asymm=asymmetric(c.first)&&asymmetric(c.second);
 res.local=(localcount(c.first,c.a)==1&&localcount(c.second,c.b)==1);
 res.descriptors=to_string(c.t)+":"+to_string(c.a.at)+":"+(c.a.mask==5?"A":"B")+":"+to_string(c.gap)+":"+to_string(c.b.at)+":"+(c.b.mask==5?"A":"B");
 W live=Y.state[0];Field difference(s);
 int t0=h+1,t1=t0+c.t,t2=t1+c.gap;
 for(int k=0;k<t2+P;k++){
   if(k>=t2)res.restore&=rot(live,X.state[k%P]);
   auto o=arc(live,s);res.clock&=o.e==X.tape.e[k%P];
   difference.update(o.d-X.tape.d[k%P]);
   if(k+1==t1||k+1==t2){
     live=canon(live);assert(live==(k+1==t1?c.first:c.second));
     vector<Patch> avail;turn(live,s,&avail);auto patch=k+1==t1?c.a:c.b;
     assert(any_of(avail.begin(),avail.end(),[&](Patch p){return p.at==patch.at&&p.mask==patch.mask&&p.sub==patch.sub;}));
     apply(live,patch);
     if(k+1==t2){
       assert(c.post2==live);
       res.left=abs(difference.z);
     }
   }else turn(live,s);
 }
 assert(rot(live,c.post2)&&abs(abs(difference.z)-res.left)<1e-12L);
 return res;
}
int main(int argc,char**argv){
 assert(argc>=3);
 prepare();ifstream in(argv[1]);string l;getline(in,l);int i=0;
 cout<<"id,s,trigger,attempts,d,de,E,Esector,de_sector,strict,pairs,hit_oracle,E_hit,strict_hit,delay,gap,restore,clock,unique_cells,asymmetric,field_end,local_plan,position_plan,d_template,d_live,post0,post2\n";
 map<tuple<W,string,string,int>,Test> cache;
 while(getline(in,l)){
   i++; if(argc>3&&i>atoi(argv[3]))break;
   istringstream f(l);string a[12];for(auto&j:a)getline(f,j,',');
   for(int s:{-1,1}){
     W x=dec(a[6]),y=dec(a[7]);
     if(s>0){turn(x,1);turn(y,1);}
     auto cal=calibrate(x,s);
     // A live detector. Stop at the first discordant innovation.
     int h=0;Field sensor(s);W observed=y;
     for(;h<P;h++){
        auto o=arc(observed,s);turn(observed,s);
        if(sensor.update(o.d)!=cal.d[h])break;
     }
     assert(h<P);
     int t=(h+1)%P;
     W alt=canon(observed);
     auto key=make_tuple(alt,tape(cal.d,t),tape(cal.e,t),s);
     if(!cache.count(key)){
       auto aligned=cal;
       rotate(aligned.d.begin(),aligned.d.begin()+t,aligned.d.end());
       rotate(aligned.e.begin(),aligned.e.begin()+t,aligned.e.end());
       cache.emplace(key,plan(alt,s,aligned));
     }
     auto&r=cache.at(key);
     auto X=orbit(x,s),Y=orbit(y,s);
     assert(X.tape.e==Y.tape.e&&X.tape.d==cal.d&&cal.e==X.tape.e);
     W ref=canon(X.state[t]);
     Run result=play(X,Y,s,h,r.both);
     auto p=[&](Set& u){return u.actions.size()==1&&u.actions.count(ref);};
     string post2="-";if(result.restore>=0)post2=hexw(r.both.actions.begin()->second.post2);
     cout<<i<<","<<s<<","<<h<<","<<r.attempted<<","<<r.drive.actions.size()<<","<<r.both.actions.size()<<","<<r.onlyE.actions.size()<<","<<r.ePure.actions.size()<<","<<r.pure.actions.size()<<","<<r.strict.actions.size()<<","<<r.both.plans<<","<<r.both.actions.count(ref)<<","<<p(r.onlyE)<<","<<p(r.strict)<<","<<result.delay<<","<<result.gap<<","<<result.restore<<","<<result.clock<<","<<result.local<<","<<result.asymm<<","<<setprecision(11)<<double(result.left)<<","<<result.script<<","<<result.descriptors<<","<<tape(cal.d,t)<<","<<tape(Y.tape.d,t)<<","<<hexw(alt)<<","<<post2<<"\n";
   }
 }
 cerr<<cache.size()<<" distinct controller states\n";
 if(argc==3)assert(i==9972);
 ifstream g(argv[2]);getline(g,l);int n=0;
 while(getline(g,l)){
   W w=dec(l.substr(0,24));n++;
   for(int s:{1,-1}){
      auto c=calibrate(w,s);auto live=w;Field sensor(s);
      for(int j=0;j<P;j++){auto p=arc(live,s);turn(live,s);assert(sensor.update(p.d)==c.d[j]);}
   }
 }
 assert(n==1653);cerr<<n<<" unmodified starts per direction, no trigger\n";
}
