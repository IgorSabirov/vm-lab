#include <algorithm>
#include <cassert>
#include <array>
#include <vector>
#include <fstream>
#include <iostream>
#include <map>
#include <string>
#include <numeric>
#include <sstream>
#include <cstdint>
#include <cstring>
#include <omp.h>
using namespace std;
using U=unsigned;
using C=uint64_t;
int n;U M;
const int MAXP=4096;
inline U rotL(U x){return ((x<<1)&M)|(x>>(n-1));}
inline U rotR(U x){return (x>>1)|((x&1)<<(n-1));}
struct X {
 U a,b,c,d;
 bool operator==(const X& y)const{return a==y.a&&b==y.b&&c==y.c&&d==y.d;}
 U need()const{return (a^b)&~((a^d)|(b^c));}
 X step(U B)const{U k=(a^b)&B;return {rotL(c),rotR(d),a^k,b^k};}
};
struct End{U reg,initial,essential,refired;int mu,period,first;X start;};
inline End evolve(X x){
 U B=0,R=x.need(),essential=0,ref=0;int mu=0,first=-1;X anchor=x;
 for(int t=0;;t++){
    auto r=x.need();
    if(r&~B){
       if(!B)first=t;
       B|=r;mu=t+1;
       anchor=x=x.step(B);essential=0;ref=0;
    }else{
       essential|=B&(x.a^x.b);ref|=r;
       x=x.step(B);
       if(x==anchor){assert(t+1-mu<MAXP);return {B,R,essential,ref,mu,t+1-mu,first,anchor};}
    }
 }
}
// Conventional base 9, i=0 printed first, digits (G,E) with -=0,0=1,+=2.
using W=array<int,14>;
int encode(const W&w,int shift=0,int rev=1,bool neg=false){
 int val=0,j=shift;
 for(int i=0;i<n;i++){val=9*val+(neg?8-w[j]:w[j]);j+=rev;if(j<0)j+=n;if(j==n)j=0;}
 return val;
}
int orbit(const W&w,int id){
 int stab=0;
 for(int s=0;s<n;s++)for(int r:{1,-1})for(int neg=0;neg<2;neg++){
    if((neg?8-w[s]:w[s])>w[0])continue;
    int z=encode(w,s,r,neg);
    if(z<id)return 0;
    stab+=z==id;
 }
 return 4*n/stab;
}
int pairs(int a,int b){return a+b;}
W project(X x){
 W q{};for(int i=0;i<n;i++)q[i]=3*pairs((x.a>>i)&1,(x.b>>i)&1)+pairs((x.c>>i)&1,(x.d>>i)&1);return q;
}
pair<string,string> label(const W& w){
 string a,b;for(int i=0;i<n;i++){a+="-0+"[w[i]/3];b+="-0+"[w[i]%3];}return {a,b};
}
string hexstr(U z){ostringstream o;o<<hex<<z;return o.str();}
struct Stat{
 C rows=0,classes=0,fields=0,run=0,unq=0,unqZ=0,unqP=0,unqEmpty=0,amb=0,common=0,diffT=0,diffP=0,diffH=0,diffessential=0,constant=0,cyc=0,nonstatessential=0,maybereplay=0,refall=0,miss=0,sameinit=0,nohit=0,zeroonly=0;
 int maxmu=0,maxp=0,maxlen=0,maxregs=0;
 void add(const Stat&a){
#define COMB(f) f+=a.f;
 COMB(rows)COMB(classes)COMB(fields)COMB(run)COMB(unq)COMB(unqZ)COMB(unqP)COMB(unqEmpty)COMB(amb)COMB(common)COMB(diffT)COMB(diffP)COMB(diffH)COMB(diffessential)COMB(constant)COMB(cyc)COMB(nonstatessential)COMB(maybereplay)COMB(refall)COMB(miss)COMB(sameinit)COMB(nohit)COMB(zeroonly)
#undef COMB
 maxmu=max(maxmu,a.maxmu);maxp=max(maxp,a.maxp);maxlen=max(maxlen,a.maxlen);maxregs=max(maxregs,a.maxregs);
 }
 void print(ostream&o,int z)const{
 o<<n<<','<<z<<','<<rows<<','<<classes<<','<<fields<<','<<run<<','<<unq<<','<<unqZ<<','<<unqP<<','<<unqEmpty<<','<<amb<<','<<common<<','<<diffT<<','<<diffP<<','<<diffH<<','<<diffessential<<','<<constant<<','<<cyc<<','<<nonstatessential<<','<<maybereplay<<','<<refall<<','<<miss<<','<<sameinit<<','<<nohit<<','<<zeroonly<<','<<maxmu<<','<<maxp<<','<<maxlen<<','<<maxregs<<'\n';}
};
const string heading="n,z,orbits,projections,fields,computed,unique,unique_with_hidden,unique_nonempty,unique_empty,ambiguous,ambiguous_common,different_first_time,different_period,different_last_time,different_essential,ends_fixed,ends_cycle,cycle_essential,cycle_inessential,refire_all,refire_missing,reg_eq_initial,no_event,unique_nonempty_with_hidden,max_mu,max_period,max_until_repeat,max_regs";
template<int K> struct Hist{
 U count[K]{};int touched[K];int used=0;
 void clear(){for(int i=0;i<used;i++)count[touched[i]]=0;used=0;}
 void inc(int k){assert(k>=0&&k<K);if(!count[k]++)touched[used++]=k;}
 string str(int offset=0){
    sort(touched,touched+used);string s;
    for(int j=0;j<used;j++){int i=touched[j];if(j)s+=';';s+=to_string(i+offset)+":"+to_string(count[i]);}
    return s;
 }
};
struct Runner{
 Hist<4096> masks,essential,period,fst,last;
 void process(const W&w,int mult,int id,ostream&o,Stat *per,ostream*fd){
   masks.clear();essential.clear();period.clear();fst.clear();last.clear();
   U hg=0,he=0,pg=0,pe=0;
   for(int i=0;i<n;i++){
      switch(w[i]/3){case 1:hg|=1u<<i;break;case 2:pg|=1u<<i;}
      switch(w[i]%3){case 1:he|=1u<<i;break;case 2:pe|=1u<<i;}
   }
   int z=__builtin_popcount(hg)+__builtin_popcount(he);
   C t=1ull<<z;
   U AND=M,OR=0,AND_E=M,OR_E=0;int mx=0,pm=0,mm=0,f0=0,same=0,nohit=0,nstat=0,nact=0,miss=0;
   Stat&st=per[z];C count=0;
   bool haveFix=false;X target{};U desired=0;int rec=0,exact=0,ident=0;
   if(fd){
      // Special pass over a nonzero stationary projection: unique fixed filling.
      int i=0;while(w[i]==4)i++;
      U old=(w[i]==8);
      for(int j=0;j<n;j++){
        int k=(j+i)%n;U v=1u<<k;
        U nxt=old^(w[k]==4);
        if(old){target.a|=v;target.d|=v;}
        if(nxt){target.b|=v;target.c|=v;}
        old=nxt;
      }
      desired=target.need();assert(project(target)==w&&target.step(desired)==target);haveFix=true;
   }
   for(U g=hg;;g=(g-1)&hg){
    for(U e=he;;e=(e-1)&he){
      X x={pg|g,pg|(hg^g),pe|e,pe|(he^e)};auto a=evolve(x);count++;
      auto b=a.reg;AND&=b;OR|=b;AND_E&=a.essential;OR_E|=a.essential;
      masks.inc(b);essential.inc(a.essential);period.inc(a.period);fst.inc(a.first+1);last.inc(a.mu);
      mm=max(mm,a.mu);mx=max(mx,a.mu+a.period);pm=max(pm,a.period);
      if(a.period==1) nstat++;else if(a.essential)nact++;
      if(a.period==1&&a.mu==0)f0++;
      nohit+=!b;same+=b==a.initial;miss+=a.refired!=b;
      if(haveFix){
         rec+=(b&desired)==desired;exact+=b==desired;ident+=a.period==1&&a.start==target;
      }
      if(!e)break;
    }
    if(!g)break;
   }
   assert(count==t);
   st.rows++;st.classes+=mult;st.run+=t;st.fields+=t*mult;
   st.maxmu=max(st.maxmu,mm);st.maxp=max(st.maxp,pm);st.maxlen=max(st.maxlen,mx);st.maxregs=max(st.maxregs,masks.used);
   st.constant+=C(nstat)*mult;st.cyc+=(t-nstat)*mult;st.nonstatessential+=C(nact)*mult;st.maybereplay+=(t-nstat-nact)*mult;st.refall+=(t-miss)*mult;st.miss+=C(miss)*mult;st.sameinit+=C(same)*mult;st.nohit+=C(nohit)*mult;
   if(masks.used==1){st.unq+=mult;if(z)st.unqZ+=mult;if(OR){st.unqP+=mult;if(z)st.zeroonly+=mult;}else st.unqEmpty+=mult;}
   else {st.amb+=mult;if(AND)st.common+=mult;}
   if(fst.used>1)st.diffT+=mult;
   if(period.used>1)st.diffP+=mult;
   if(last.used>1)st.diffH+=mult;
   if(essential.used>1)st.diffessential+=mult;
   auto [lg,le]=label(w);
   o<<n<<','<<id<<','<<lg<<','<<le<<','<<mult<<','<<z<<','<<t<<','<<masks.used<<','<<AND<<','<<OR<<','<<masks.str()<<','<<fst.str(-1)<<','<<last.str(-1)<<','<<period.str()<<','<<nstat<<','<<same<<','<<AND_E<<','<<OR_E<<','<<essential.used<<','<<miss<<','<<mx<<','<<f0;
   if(fd)o<<','<<desired<<','<<rec<<','<<exact<<','<<ident;
   o<<'\n';
 }
};
const string head="n,key,G,E,weight,z,size,num_masks,forced,possible,mask_hist,first_hist,last_hist,period_hist,to_fixed,same_as_first_check,forced_essential,possible_essential,num_essential_masks,not_all_reappear,max_repeat,no_event_fixed";
int main(int argc,char**argv){
 if(argc!=4)return 2;
 string dir=argv[1];char mode=argv[2][0];int top=atoi(argv[3]);
 bool fix=mode=='f';
 ofstream all(dir+"/"+(fix?"fixed_cover":"summary")+".csv");all<<heading<<'\n';
 for(n=3;n<=top;n++){
   M=(1u<<n)-1;double start=omp_get_wtime();
   ofstream out(dir+"/"+(fix?"stationary_":"classes_")+to_string(n)+".csv");out<<head;
   if(fix){out<<",original_R,count_includes_R,count_exact_R,count_exact_field";}out<<'\n';
   int maxid=fix?int(M+1):1;if(!fix)for(int i=0;i<n;i++)maxid*=9;
   int blocks=fix?64:256;vector<string>buffers(blocks);
   vector<array<Stat,26>> per(blocks);
#pragma omp parallel for schedule(dynamic,1)
   for(int piece=0;piece<blocks;piece++){
     Runner sim;ostringstream s;
     for(int val=int(C(maxid)*piece/blocks);val<int(C(maxid)*(piece+1)/blocks);val++){
       W w{};int id=val;
       if(fix){
         U z=val^rotL(val);if(z==M)continue;
         for(int i=0;i<n;i++)w[i]=(z>>i)&1?4:((val>>i)&1?8:0);
         // for n>9 use a ternary key for G only
         id=0;for(int j=0;j<n;j++)id=id*3+w[j]/4;
         int stab=0;bool reject=false;
         for(int j=0;j<n&&!reject;j++)for(int side:{1,-1})for(int neg=0;neg<2;neg++){
            int value=0;for(int k=0;k<n;k++){int a=w[(j+k*side+n)%n]/4;value=value*3+(neg?2-a:a);}
            if(value<id)reject=true;
            stab+=value==id;
         }
         if(!reject)sim.process(w,4*n/stab,id,s,per[piece].data(),&out);
       }else{
         int k=val;for(int i=n-1;i>=0;i--){w[i]=k%9;k/=9;}
         int mult=orbit(w,id);
         if(mult)sim.process(w,mult,id,s,per[piece].data(),nullptr);
       }
     }
     buffers[piece]=s.str();
   }
   array<Stat,26> tot{};Stat sum;
   for(int i=0;i<blocks;i++){out<<buffers[i];for(int j=0;j<=2*n;j++)tot[j].add(per[i][j]);}
   for(int j=0;j<=2*n;j++){if(tot[j].rows)tot[j].print(all,j);sum.add(tot[j]);}
   sum.print(all,-1);assert(sum.classes==(fix?(1ULL<<n)-(n%2?0:2):C(maxid)));if(!fix)assert(sum.fields==(1ULL<<(4*n)));
   cout<<(fix?"fixed ":"all ")<<n<<" reps "<<sum.rows<<" actual runs "<<sum.run<<" unique "<<sum.unq<<" max return "<<sum.maxlen<<" sec "<<omp_get_wtime()-start<<endl;
 }
}
