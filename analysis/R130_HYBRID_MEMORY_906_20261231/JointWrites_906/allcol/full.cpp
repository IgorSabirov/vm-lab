// Sweep all trits at the first changed I. Two bitplanes per species.
#include <bits/stdc++.h>
#ifdef __BMI2__
#include <immintrin.h>
#endif
using namespace std;
using U=uint64_t;
U ext(U a,U m){
#ifdef __BMI2__
 return _pext_u64(a,m);
#else
 U out=0; for(U b=1;m && a;b<<=1,m&=m-1) if((m&-m)&a)out|=b;return out;
#endif
}
U dep(U a,U m){
#ifdef __BMI2__
 return _pdep_u64(a,m);
#else
 U out=0;for(;m&&a;m&=m-1,a>>=1)if(a&1)out|=m&-m;return out;
#endif
}
int pc(U m){return __builtin_popcountll(m);}
U right1(U a,int n){return (a>>1)|((a&1)<<(n-1));}
struct Cmd{
 U s,t,j,k; int countE;
 bool same(const Cmd& p)const{return s==p.s && t==p.t && j==p.j && k==p.k;}
};
struct R{
 U a,b,c,d; // two A, then two B bitplanes
 int n;
 U A()const{return a|b;}
 U B()const{return c|d;}
 Cmd cmd(int dir)const{
   U f=a&~b,g=b&~a,h=c&~d,i=d&~c;
   U s=f&h,t=g&i,j=(f&~B())&right1(h&~A(),n),k=(i&~A())&right1(g&~B(),n);
   return {s,t,j,k,pc(A()&B())+(dir>0?pc(k)-pc(t):pc(j)-pc(s))};
 }
 void Q(int dir){
   if(dir>0){a=right1(a,n);b=right1(b,n);}
   else {a=(a>>(n-1))^((a<<1)&((U(1)<<n)-1));b=(b>>(n-1))^((b<<1)&((U(1)<<n)-1));}
 }
 void L(int dir){
   U x=a,y=c;
   if(dir>0){a=b;b=x^(b&B());c=d;d=y^(d&(x|a));}
   else{a=b^(x&B());c=d^(y&(x|b));b=x;d=y;}
 }
 void I(Cmd C){
   auto [s,t,j,k,e]=C;
   if(!(s|t|j|k))return;
   if((j|k)>>(n-1)){
     Q(1);c=right1(c,n);d=right1(d,n);
     s>>=1;t>>=1;j>>=1;k>>=1; // cell 0 is consumed
   }
   U keep=~((j|k)<<1);
   U st=ext(s|t,keep),holes=0;
   while(st){U u=st&-st;holes|=u<<(1+pc(holes));st^=u;}
   auto move=[&](U x){return dep(ext(x,keep),~holes);};
   a=move(a);d=move(d);
   b=move((b|k)&~t)|(move(t)<<1);
   c=move((c|j)&~s)|(move(s)<<1);
   n+=pc(s|t)-pc(j|k);assert(n>0&&n<63);
 }
 void step(Cmd C,int dir){
   I(C); if(dir>0)Q(1); L(dir);if(dir<0)Q(-1);
 }
 string str()const{
   string z;
   for(int i=0;i<n;i++)z+="0123456789ABCDEF"[((a>>i)&1)+4*((b>>i)&1)+2*((c>>i)&1)+8*((d>>i)&1)];
   return z;
 }
 bool rot(const R &x)const{
   if(n!=x.n || pc(a)!=pc(x.a)||pc(b)!=pc(x.b)||pc(c)!=pc(x.c)||pc(d)!=pc(x.d))return false;
   string z=str();return (z+z).find(x.str())!=string::npos;
 }
 static R parse(string z){
   R x={0,0,0,0,(int)z.size()};
   for(int i=0;i<x.n;i++){int v=string("0123456789ABCDEF").find(z[i]);U bit=U(1)<<i;
    if(v&1)x.a|=bit;if(v&4)x.b|=bit;if(v&2)x.c|=bit;if(v&8)x.d|=bit;}
   return x;
 }
};
string canon(string z){string y=z;for(int i=1;i<(int)z.size();i++)y=min(y,(z+z).substr(i,z.size()));return y;}
struct Source{string w,z,sched;int k,dir;};
const int limit=720;
struct Counts{array<long,limit+2> hist{};long equalI=0;vector<string> cand;};
int main(){
 ifstream in("inputs/G3.csv");string row;getline(in,row);int starts=0;map<pair<int,string>,Source> phases;
 while(getline(in,row)){
  starts++;if(row.back()=='\r')row.pop_back();
  string w=row.substr(0,24),e=row.substr(row.rfind(',')+1);
  for(int dir:{1,-1}){
    R r=R::parse(w);if(dir<0){r.L(-1);r.Q(-1);reverse(e.begin(),e.end());}
    string org=canon(r.str());
    for(int k=0;k<72;k++){
      auto c=r.cmd(dir);assert(c.countE==e[k%e.size()]-'0');
      string z=canon(r.str()),sched=(e+e).substr(k%e.size(),e.size());
      auto [it,ok]=phases.emplace(make_pair(dir,z),Source{w,z,sched,k,dir});
      assert(it->second.sched==sched);
      R test=r;r.step(c,dir);R u=r;
      if(dir>0){u.L(-1);u.Q(-1);}else{u.Q(1);u.L(1);}
      auto v=u; u.I(u.cmd(1));if(!u.rot(test)){cerr<<dir<<" "<<k<<" "<<test.str()<<" "<<r.str()<<" "<<v.str()<<" "<<u.str()<<endl;abort();}
    }
    assert(canon(r.str())==org);
  }
 }
 assert(starts==1653);
 vector<Source> S;for(auto &[key,v]:phases)S.push_back(v);
 cerr<<"oriented phases "<<S.size()<<endl;
 vector<array<U,2>> A,B;
 for(int h:{6,4}){
   auto &v=(h==6?A:B);
   for(int f=0;f<(1<<h);f++)for(int g=0;g<(1<<h);g++)if((f|g)==(1<<h)-1)v.push_back({U(f),U(g)});
 }
 assert(A.size()*B.size()==59049);
 vector<Counts> cnt(S.size());
 #pragma omp parallel for schedule(dynamic,8)
 for(int p=0;p<(int)S.size();p++){
   auto &[w,z,e,k,dir]=S[p];auto &res=cnt[p];
   R x=R::parse(z);assert(pc(x.A())==6&&pc(x.B())==4);
   auto ref=x.cmd(dir);int len=e.size();array<int,limit> clock;
   for(int i=0;i<limit;i++)clock[i]=e[i%len]-'0';
   vector<array<U,2>> bset;
   for(auto [c,d]:B)bset.push_back({dep(c,x.B()),dep(d,x.B())});
   for(auto [l,m]:A){
    U a=dep(l,x.A()),b=dep(m,x.A());
    for(auto [c,d]:bset){
     R y={a,b,c,d,x.n};auto C=y.cmd(dir);
     if(C.same(ref)){res.equalI++;continue;}
     if(C.countE!=clock[0]){res.hist[0]++;continue;}
     R org=y;
     int t=0;
     for(;;){
      y.step(C,dir);++t;
      if(t%len==0 && y.rot(org)){t=-t;break;}
      if(t>=limit)break;
      C=y.cmd(dir);if(C.countE!=clock[t])break;
     }
     if(t<0||t==limit){
       ostringstream s;s<<dir<<","<<w<<","<<k<<","<<z<<","<<org.str()<<","<<e<<","<<-t<<"\n";
       res.cand.push_back(s.str());
     }
     res.hist[t<0?limit+1:t]++;
    }
   }
 }
 ofstream cfile("allcol/candidates.csv"),vfile("allcol/phases.csv");
 cfile<<"dir,start,k,preI,other,E,return_steps_or_minus_limit\n";
 vfile<<"dir,start,k,preI,E,sameI_now,dE_now,dE_later,unresolved,return,max_delay\n";
 cout<<"dir,kind,delay,n\n";
 for(int sign:{1,-1}){
  Counts total;
  for(int p=0;p<(int)S.size();p++)if(S[p].dir==sign){
    auto &[w,z,e,k,dir]=S[p];auto &r=cnt[p];int last=0;
    for(int i=0;i<=limit+1;i++){total.hist[i]+=r.hist[i];if(i<limit&&r.hist[i])last=i;}
    total.equalI+=r.equalI;
    for(auto &s:r.cand)cfile<<s;
    assert(accumulate(r.hist.begin(),r.hist.end(),r.equalI)==59049);
    vfile<<dir<<","<<w<<","<<k<<","<<z<<","<<e<<","<<r.equalI<<","<<r.hist[0]<<","<<accumulate(r.hist.begin()+1,r.hist.begin()+limit,0L)<<","<<r.hist[limit]<<","<<r.hist[limit+1]<<","<<last<<"\n";
  }
  cout<<sign<<",same_first_I,,"<<total.equalI<<"\n";
  for(int i=0;i<limit;i++)if(total.hist[i])cout<<sign<<",diverged,"<<i<<","<<total.hist[i]<<"\n";
  cout<<sign<<",unresolved,,"<<total.hist[limit]<<"\n"<<sign<<",return,,"<<total.hist[limit+1]<<"\n";
 }
 return 0;
}
