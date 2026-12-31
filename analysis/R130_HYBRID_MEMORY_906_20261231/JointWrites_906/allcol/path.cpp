// Minimum number of modified writes to reach each certified first difference.
// Gauge: use the cut of the reference orbit, rotate back only at period boundary.
#define main initial_scan
#include "full.cpp"
#undef main
int binId[1<<20],expandBits[59049];
void build(){
 int c=0;
 for(int a=0;a<1024;a++)for(int b=0;b<1024;b++)if((a|b)==1023){
    int f=a|(b<<10);binId[f]=c;expandBits[c++]=f;}
 assert(c==59049);
}
int code(const R&r){return binId[ext(r.a,r.A())|(ext(r.c,r.B())<<6)|(ext(r.b,r.A())<<10)|(ext(r.d,r.B())<<16)];}
R decode(const R&ref,int h){
 int t=expandBits[h];U am=ref.A(),bm=ref.B();
 return {dep(t,am),dep(t>>10,am),dep(t>>6,bm),dep(t>>16,bm),ref.n};
}
R rotateR(R r,int k){
 if(!k)return r;
 auto rot=[&](U x){return (x>>k)|((x&((U(1)<<k)-1))<<(r.n-k));};
 return {rot(r.a),rot(r.b),rot(r.c),rot(r.d),r.n};
}
struct Orbit{vector<R> phase;string w;int d,turn;};
vector<Orbit> orbits(){
 vector<Orbit> seq;set<pair<int,string>> seen;
 ifstream in("inputs/G3.csv");string row;getline(in,row);
 while(getline(in,row)){
  string w=row.substr(0,24);
  for(int dir:{1,-1}){
   R x=R::parse(w);if(dir<0){x.L(-1);x.Q(-1);}
   string z=x.str();
   if(seen.count({dir,canon(z)}))continue;
   Orbit o={{},w,dir,0};
   do{
    assert(seen.insert({dir,canon(x.str())}).second);
    o.phase.push_back(x);x.step(x.cmd(dir),dir);
   }while(canon(x.str())!=canon(z));
   o.turn=(x.str()+x.str()).find(z);
   assert(rotateR(x,o.turn).str()==z);seq.push_back(o);
  }
 }
 assert(seq.size()==1468&&seen.size()==62856);
 return seq;
}
struct Result{long visited=0,stopped=0,active=0,edges=0;string targets;};
using Index=map<pair<int,string>,vector<string>>;
Result solve(const Orbit&o,const Index&index,bool both){
 const auto &v=o.phase;int P=v.size(),d=o.d;
 const int B=59049;
 const int inf=INT_MAX;
 vector<int> cost(B*P,inf),parent(B*P,-1),delayed(B*P,inf);
 vector<Cmd> cmd;vector<U> base;
 vector<vector<int>> queue(1);
 Result out;
 for(int p=0;p<P;p++){
   R a=v[p];cmd.push_back(a.cmd(d));int t=p*B+code(a);
   cost[t]=0;queue[0].push_back(t);
   a.I(cmd.back());if(d>0)a.Q(d);a.L(d);
   U bothPos=a.A()&a.B();
   base.push_back(((d>0?a.a:a.b)&bothPos)|(((d>0?a.c:a.d)&bothPos)<<32));
 }
 for(int z=0;z<(int)queue.size();z++){
   for(size_t h=0;h<queue[z].size();h++){
    int t=queue[z][h];if(cost[t]!=z)continue;
    int p=t/B,q=(p+1)%P;
    R x=decode(v[p],t%B);out.visited++;
    if(!x.cmd(d).same(cmd[p])){out.stopped++;continue;}
    out.active++;
    x.I(cmd[p]);if(d>0)x.Q(d);x.L(d);
    assert(x.n<32);
    // F instead of g changes sign-specific single bit of the trit.
    U together=x.A()&x.B();
    U mask=((d>0?x.a:x.b)&together)|(((d>0?x.c:x.d)&together)<<32);
    if(both)mask&=base[p];
    for(U sub=mask;;sub=(sub-1)&mask){
      R y=x;
      if(d>0){y.b^=uint32_t(sub);y.d^=sub>>32;}
      else {y.a^=uint32_t(sub);y.c^=sub>>32;}
      if(d<0)y.Q(d);
      if(!q)y=rotateR(y,o.turn);
      assert(y.A()==v[q].A()&&y.B()==v[q].B());
      int u=B*q+code(y),nz=z+pc(sub);out.edges++;
      if(!sub)delayed[u]=min(delayed[u],nz);
      if(cost[u]>nz){
        cost[u]=nz;parent[u]=t;
        if(nz>=(int)queue.size())queue.resize(nz+1);
        queue[nz].push_back(u);
      }
      if(!sub)break;
    }
   }
   vector<int>().swap(queue[z]);
 }
 ostringstream s;
 for(int p=0;p<P;p++){
   string init=v[p].str(),ref=canon(init);
   auto it=index.find({d,ref});if(it==index.end())continue;
   for(auto &alt:it->second){
     R y=rotateR(R::parse(alt),(ref+ref).find(init));
     assert(y.A()==v[p].A()&&y.B()==v[p].B());
     int u=B*p+code(y);
     s<<d<<","<<o.w<<","<<p<<","<<ref<<","<<alt<<","<<(cost[u]==inf?-1:cost[u])<<","<<(delayed[u]==inf?-1:delayed[u])<<",";
     if(cost[u]!=inf){
       vector<int> ids;
       for(int r=u; r>=0; r=parent[r])ids.push_back(r);
       reverse(ids.begin(),ids.end());
       for(int id:ids)s<<id/B<<":"<<decode(v[id/B],id%B).str()<<" ";
     }
     s<<"\n";
   }
 }
 out.targets=s.str();return out;
}
int main(int argc,char**argv){
 bool both=argc>1;build();Index ix;string line;
 ifstream in("allcol/candidates.csv");getline(in,line);int n=0;
 while(getline(in,line)){
  istringstream t(line);string a[7];for(auto &u:a)getline(t,u,',');
  assert(stoi(a[6])>0);ix[{stoi(a[0]),a[3]}].push_back(a[4]);n++;
 }
 assert(n==65844);
 auto O=orbits();vector<Result> r(O.size());
 #pragma omp parallel for schedule(dynamic)
 for(int i=0;i<int(O.size());i++)r[i]=solve(O[i],ix,both);
 string prefix=both?"allcol/both":"allcol/actual";ofstream log(prefix+"_graph.csv");
 ofstream t(prefix+"_paths.csv");
 t<<"dir,orbit,phase,preI,other,minimum,minimum_delayed,path_preI\n";
 log<<"dir,orbit,P,visited,stopped,active,edges\n";int m=0;
 for(int i=0;i<int(O.size());i++){
  auto &g=r[i];log<<O[i].d<<","<<O[i].w<<","<<O[i].phase.size()<<","<<g.visited<<","<<g.stopped<<","<<g.active<<","<<g.edges<<"\n";
  t<<g.targets;m+=count(g.targets.begin(),g.targets.end(),'\n');
 }
 assert(m==n);
}
