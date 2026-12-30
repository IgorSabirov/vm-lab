// Population and passage-count audit for G. Enumerate labelled words with exact rotation multiplicities.
#include "engine.hpp"
using I64=long long;
const int H=64;
const L G=rule("048C15D92EA6FB73"),R=inv(G);
struct Counts{
 int m[2]{},p[2]{},x[2]{},e1[2]{},e3[2]{},act=0;
 Counts(const W&w){
   const int n=w.size();
   for(int i=0;i<n;i++){
      int u=w[i],j=w[i+1==n?0:i+1];int a=A(u),b=B(u);
      p[0]+=u&1;p[1]+=(u>>1)&1;x[0]+=(u>>2)&1;x[1]+=(u>>3)&1;
      m[0]+=!!a;m[1]+=!!b;
      // A hidden forward crossing 84 is 2,2; delayed C is 2,2. Neither affects e3-e1.
      if(a&&b){e1[0]+=a==1;e1[1]+=b==1;e3[0]+=a==3;e3[1]+=b==3;}
      act+=u==3||u==12||merge(u,j);
   }
 }
 bool target()const{return p[0]==2&&p[1]==2&&x[0]==2&&x[1]==2;}
 bool same()const{return p[0]==p[1]&&p[0]==x[0]&&p[0]==x[1];}
 int tri(int i)const{return p[i]+x[i]-m[i];}
 string load()const{return string{char(p[0]+48),char(p[1]+48),char(x[0]+48),char(x[1]+48)};}
 int diff()const{return p[0]+x[0]-p[1]-x[1];}
};
void check(const Counts &b,const Counts &a){ // b before, a after in forward time
  for(int i=0;i<2;i++){
    assert(a.m[i]==b.m[i]&&a.p[i]==b.x[i]);int d=a.e3[i]-a.e1[i];
    assert(d==a.x[i]-b.p[i]&&d==a.tri(i)-b.tri(i));
  }
}
struct Trial{
 int hit=0,hitany=0,exit=0,first[H+1]{},period=0,tot=0,totalany=0,pa=0,pb=0,xa=0,xb=0;
 int first_nonneutral=0;
};
struct Tot{
 I64 n=0,h1=0,hh=0,any1=0,any=0,e1=0,eh=0,n0=0,allneutral=0,noret=0,per=0,kept=0,under=0,vis=0,visany=0,pa=0,pb=0,xa=0,xb=0,ab=0,absd=0,history[H+1]{},mass[H+1]{};
 void add(const Trial&t,int k){
   n+=k;h1+=k*(t.hit==1);hh+=k*!!t.hit;any1+=k*(t.hitany==1);any+=k*!!t.hitany;e1+=k*(t.exit==1);eh+=k*!!t.exit;
   n0+=k*(t.first_nonneutral!=1);allneutral+=k*!t.first_nonneutral;
   per+=k*!!t.period;noret+=k*(t.period>0&&!t.hit);kept+=k*(t.period>0&&!t.exit);under+=k*(t.period==0&&!t.hit);
   vis+=k*t.tot;visany+=k*t.totalany;pa+=k*t.pa;pb+=k*t.pb;xa+=k*t.xa;xb+=k*t.xb;
   int a=t.pa+t.xa-t.pb-t.xb;ab+=k*(a==0);absd+=k*abs(a);history[t.hit]+=k;
   for(int j=1;j<=H;j++)mass[j]+=k*t.first[j];
 }
 void emit(ostream &o,const string&key){o<<key<<","<<n<<","<<h1<<","<<hh<<","<<any1<<","<<any<<","<<e1<<","<<eh<<","<<n0<<","<<allneutral<<","<<per<<","<<noret<<","<<kept<<","<<under<<","<<vis<<","<<visany<<","<<pa<<","<<pb<<","<<xa<<","<<xb<<","<<ab<<","<<absd<<"\n";}
};
Trial scan(const W&w,int s){
 Trial t;W u=w;Counts a(u);
 int x0=a.x[0],x1=a.x[1],p0=a.p[0],p1=a.p[1];
 for(int j=1;j<=H;j++){
    u=step(u,s==1?G:R,s);Counts b(u);
    if(s>0)check(a,b);else check(b,a);
    if(!t.first_nonneutral&&(b.tri(0)!=a.tri(0)||b.tri(1)!=a.tri(1)))t.first_nonneutral=j;
    if(b.target()){if(!t.hit)t.hit=j;t.tot++;t.first[j]=1;}
    else if(!t.exit)t.exit=j;
    if(b.same()){if(!t.hitany)t.hitany=j;t.totalany++;}
    if(!t.period&&u.size()==w.size()&&b.p[0]==p0&&b.x[0]==x0&&b.p[1]==p1&&b.x[1]==x1&&rotmin(u)==w)t.period=j;
    t.pa+=b.p[0];t.pb+=b.p[1];t.xa+=b.x[0];t.xb+=b.x[1];a=b;
 }
 if(s>0){assert(t.pa-t.xa==x0-a.x[0]&&t.pb-t.xb==x1-a.x[1]);}
 else {assert(t.xa-t.pa==p0-a.p[0]&&t.xb-t.pb==p1-a.p[1]);}
 return t;
}
map<string,Tot> counts;
map<string,I64> trans;
I64 measured=0;
void test(const W&w,int rotation){
 int n=w.size();Counts a(w);if(!a.m[0]||!a.m[1])return;
 bool both=a.m[0]==3&&a.m[1]==3;
 if(n>5&&!both&&!a.target())return;
 measured+=rotation;
 string mn=to_string(a.m[0])+to_string(a.m[1]);int per=-1;
 bool possible=a.m[0]>=2&&a.m[0]<=4&&a.m[1]>=2&&a.m[1]<=4;
 for(int s:{1,-1}){
   string ns=to_string(n)+","+to_string(s)+",";
   Trial t=scan(w,s);
   if(!possible)assert(!t.hit&&!a.target());
   if(per<0)per=t.period;else assert(per==t.period);
   if(n<=5){counts[ns+"all"].add(t,rotation);counts[ns+(possible?"admissible":"forbidden")].add(t,rotation);}
   if(a.target()){
     counts[ns+"2222"].add(t,rotation);counts[ns+"2222_"+mn].add(t,rotation);
     if(n>=5)trans[ns+"2222,"+mn+","+Counts(step(w,s==1?G:R,s)).load()]+=rotation;
   }
   if(both){
      counts[ns+"three"].add(t,rotation);counts[ns+(a.target()?"three_target":"three_other")].add(t,rotation);
      if(a.load()=="3333")counts[ns+"three_full"].add(t,rotation);
      trans[ns+"three,"+a.load()+","+Counts(step(w,s==1?G:R,s)).load()]+=rotation;
   }
 }
}
int C(int n,int k){return k>n?0:k==0?1:n*C(n-1,k-1)/k;}
void census(int n){
 if(n<=5){
   for(int z=0;z<1<<(4*n);z++){
      W w(n,0);for(int i=0;i<n;i++)w[i]=(z>>(4*i))&15;
      int k=0;bool ok=true;for(int i=0;i<n;i++){auto u=w.substr(i)+w.substr(0,i);if(u<w){ok=false;break;}k+=u==w;}
      if(ok)test(w,n/k);
   }
 }else{
   vector<W> three,two;W w(n,0);
   for(int z=0;z<1<<(2*n);z++){
     int a=0,b=0,m=0;for(int i=0;i<n;i++){int u=(z>>(2*i))&3;w[i]=char(u);a+=u&1;b+=u>>1;m+=!!u;}
     if(m==3)three.push_back(w);
     if(a==2&&b==2)two.push_back(w);
   }
   auto join=[&](const vector<W>&items,bool only){
     for(const W &a:items){
       if(rotmin(a)!=a)continue;
       for(const W &b:items){
         for(int i=0;i<n;i++)w[i]=v(a[i],b[i]);
         int k=0;
         // words are canonized by their pair of whole tracks, not nibble order
         bool canon=true;for(int i=0;i<n;i++)if(a.substr(i)+a.substr(0,i)==a){auto y=b.substr(i)+b.substr(0,i);if(y<b){canon=false;break;}k+=y==b;}
         if(!canon)continue;
         Counts st(w);
         if(only&&st.m[0]==3&&st.m[1]==3)continue;
         test(rotmin(w),n/k);
       }
     }
   };
   join(three,false);join(two,true);
 }
 for(int s:{1,-1}){
   auto num=[&](const string&tag){auto it=counts.find(to_string(n)+","+to_string(s)+","+tag);return it==counts.end()?0LL:it->second.n;};
   if(n<=5)assert(num("all")== (1<<(4*n))-2*(1<<(2*n))+1);
   assert(num("three")==C(n,3)*C(n,3)*729);
   assert(num("three_target")==C(n,3)*C(n,3)*36);
   assert(num("2222")==I64(C(n,2))*C(n,2)*C(n,2)*C(n,2));
 }
 cerr<<"through "<<n<<" starts "<<measured<<endl;
}
#ifndef AUDIT
int main(int argc,char**argv){
 assert(argc==2);string out=string(argv[1])+"/";
 for(int n=1;n<=8;n++)census(n);
 ofstream o(out+"loads.csv"),a(out+"hits.csv"),b(out+"steps.csv");
 o<<"N,sign,group,words,at1,hit64,equal1,equal64,other1,other64,zero1,zero64,cyclic,no_hit_cycle,all_hit_cycle,no_hit_open,visits,equal_visits,sum_pa,sum_pb,sum_xa,sum_xb,same_totals,abs_diff_sum\n";
 a<<"N,sign,group,step,first_at_step,at_step\n";b<<"N,sign,group,origin,destination,words\n";
 for(auto&[k,v]:counts){v.emit(o,k);for(int t=1;t<=H;t++)a<<k<<","<<t<<","<<v.history[t]<<","<<v.mass[t]<<"\n";}
 for(auto&[k,v]:trans)b<<k<<","<<v<<"\n";
 cout<<"Checked "<<measured<<" labelled inputs over "<<2*H*measured<<" oriented full steps including multiplicity."<<endl;
}

#endif
