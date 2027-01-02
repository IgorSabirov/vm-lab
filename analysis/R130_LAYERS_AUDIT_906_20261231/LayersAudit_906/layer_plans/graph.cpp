#define main archived_main
#include "feedback.cpp"
#undef main
#include <queue>
#include <unordered_map>
#include <stdexcept>
struct Key{
 int phase,cost;W w;bool operator==(const Key&q)const{return phase==q.phase&&cost==q.cost&&w==q.w;}
};
struct Hash{size_t operator()(const Key&k)const noexcept{
 size_t x=131*k.phase+k.cost;for(auto u:k.w)x=x*31+u;return x;
}};
struct Node{
 Key k;int t;
 vector<int> prev;
 int win=0;
};
struct Edge{int time;string desc;int dst,hit;};
struct Result{int cost=100,t=1000000;set<string>first;string schedule;};
W nxt(W x,int &e){
 e=rewrite(x,-1).e;turn(x,-1);shift(x,-1);return canon(x);
}
void solve(string alt,string x1,string x2,bool multi){
 W y=dec(alt),x[]={dec(x1),dec(x2)};int E[P];W X[P][2];Result res[2];
 for(int t=0;t<P;t++){
  for(int j=0;j<2;j++){X[t][j]=x[j];int e;x[j]=nxt(x[j],e);if(j)assert(e==E[t]);else E[t]=e;}
 }
 assert(x[0]==dec(x1)&&x[1]==dec(x2));
 W free=y;
 for(int t=0;t<P;t++){
  int e;free=nxt(free,e);assert(e==E[t]);
 }
 assert(free==y);
 // Reachability before the last correction, modulo a joint rotation and a full clock cycle.
 unordered_map<Key,int,Hash> id;
 vector<Node> nodes;vector<string> paths;
 auto add=[&](Key k,int t,string record){
  auto p=id.emplace(k,int(nodes.size()));
  if(p.second){nodes.push_back({k,t,{}});paths.push_back(record);}
  return p.first->second;
 };
 vector<Edge> roots;vector<int> seeds;
 add({0,0,y},0,"");
 for(int j=0;j<(int)nodes.size();j++){
  if(j>1000000)throw runtime_error("unclosed graph");
  auto [phase,cost,w]=nodes[j].k;int t=nodes[j].t;
  int p=(phase+1)%P;
  if(rewrite(w,-1).e!=E[phase])continue;
  vector<Patch> opts;turn(w,-1,&opts);
  for(unsigned m=0;m<(1u<<opts.size());m++){
   int c=cost+__builtin_popcount(m);
   if(c>3||(!multi&&c>cost+1))continue;
   W z=w;string a;
   for(int i=0;i<int(opts.size());i++)if(m&(1u<<i)){
    Patch q=opts[i];apply(z,q);a+=to_string(q.at)+(q.mask==5?"A":"B");
   }
   shift(z,-1);z=canon(z);
   int hit=0,dst=-1;string record=paths[j];if(m)record+=to_string(t)+"@"+a+"/";
   for(int b=0;b<2;b++)if(z==X[p][b]){
    if(c<res[b].cost|| (c==res[b].cost&&t+1<res[b].t))res[b].cost=c,res[b].t=t+1,res[b].schedule=record;
    hit|=1<<(4*b+c);
   }
   if(hit){if(!nodes[j].win)seeds.push_back(j);nodes[j].win|=hit;}
   // After the final edit an unequal pair can never become equal by reversible free motion.
   if(c<3){dst=add({p,c,z},t+1,record);if(cost>0)nodes[dst].prev.push_back(j);}
   if(cost==0&&m)roots.push_back({phase,to_string(phase)+"@"+a,dst,hit});
  }
 }
 // Reachability to a target by exact total cost, propagated only after a nonempty first edit.
 for(int z=0;z<(int)seeds.size();z++){
  int j=seeds[z];
  for(int u:nodes[j].prev)if((nodes[j].win|nodes[u].win)!=nodes[u].win){
    nodes[u].win|=nodes[j].win;seeds.push_back(u);
  }
 }
 for(auto &r:roots){
  int hit=r.hit|(r.dst<0?0:nodes[r.dst].win);
  for(int b=0;b<2;b++)if(res[b].cost<=3&&(hit&(1<<(b*4+res[b].cost))))res[b].first.insert(r.desc);
 }
 set<string> both;
 for(auto &k:res[0].first)if(res[1].first.count(k))both.insert(k);
 cout<<alt<<","<<x1<<","<<x2<<","<<int(multi)<<","<<nodes.size();
 for(auto &r:res){
  cout<<","<<(r.cost>3?-1:r.cost)<<","<<(r.cost>3?-1:r.t)<<","<<r.first.size()<<",";
  for(auto &a:r.first)cout<<a<<"/";
 }
 cout<<","<<res[0].schedule<<","<<res[1].schedule;cout<<","<<both.size()<<",";
 for(auto &a:both)cout<<a<<"/";
 cout<<endl;
}
int main(int argc,char**argv){
 prepare();
 string y,u,v;
 cout<<"Y,X0,X1,multi,nodes,cost0,t0,n_first0,first0,cost1,t1,n_first1,first1,plan0,plan1,n_common,common"<<endl;
 while(cin>>y>>u>>v){solve(y,u,v,false);solve(y,u,v,true);}
}
