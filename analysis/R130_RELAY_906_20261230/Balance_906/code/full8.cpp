// Determine all confounders of the 2222 inputs WITHOUT presupposing any load.
// Generate equality patterns on each of the two alphabets. The full zero-lag
// and shifted information vector on the first cut is invariant to relabelling,
// even when one of the four names is 0. Apply the actual dynamics after naming.
#define main other_main
#include "census.cpp"
#undef main
#include <omp.h>
struct Trie{
 int H;
 vector<unordered_map<W,int>> maps;
 vector<W> leaves;
 Trie(int d):H(d),maps(d){}
 static W add(W key,int id){key.append((const char*)&id,4);return key;}
 void insert(W w,const L&law,int s){
   W base=w;int k=0;
   for(int i=0;i<H;i++){
      auto& D=maps[i];k=D.try_emplace(add(profile(w),k),D.size()).first->second;
      if(i+1<H)w=step(w,law,s);
   }
   assert(k==(int)leaves.size());leaves.push_back(base);
 }
 int find(W w,int k,const L&law,int s) const{
    for(int i=1;i<H;i++){
       w=step(w,law,s);
       auto it=maps[i].find(add(profile(w),k));
       if(it==maps[i].end())return -1;k=it->second;
    }
    return k;
 }
};
W normalized(const W &w){
 int m[4]={-1,-1,-1,-1},c=0;W y;
 for(int x:w){if(m[x]<0)m[x]=c++;y+=char(m[x]);}return y;
}
struct Shape{W w;array<W,8> rot,ref;vector<W> names;};
vector<Shape> library(){
 vector<Shape> z;
 for(int i=0;i<65536;i++){
   W w;for(int j=0;j<8;j++)w+=char((i>>(2*j))&3);
   if(w!=normalized(w))continue;
   Shape a;a.w=w;
   for(int j=0;j<8;j++){W r=w.substr(j)+w.substr(0,j);a.rot[j]=normalized(r);reverse(r.begin(),r.end());a.ref[j]=normalized(r);}
   array<int,4> p{0,1,2,3};set<W> vals;
   do{W r;for(int u:w)r+=char(p[u]);vals.insert(r);}while(next_permutation(p.begin(),p.end()));
   for(auto a1:vals)a.names.push_back(a1);
   z.push_back(move(a));
 }
 assert(z.size()==2795);return z;
}
W pack(const W&a,const W&b){
 W w(8,0);for(int j=0;j<8;j++)w[j]=v(a[j],b[j]);return w;
}
int orbit(const Shape&a,const Shape&b){
 // use all rotations, including reflections whose fixed axes
 // go through the seams. A single pattern representative is expanded.
 int stab=0;
 auto base=tie(a.w,b.w);
 for(int j=0;j<8;j++){
   auto x=tie(a.rot[j],b.rot[j]),y=tie(b.ref[j],a.ref[j]);
   if(x<base||y<base)return 0;
   stab+=(x==base)+(y==base);
 }
 assert(stab>0 && 16%stab==0);return 16/stab;
}
int main(int argc,char**argv){
 assert(argc==2);init();ifstream in("inputs/fit.txt");W st;in>>st;f=rule(st);g=inv(f);assert(sym(f));
 const auto shapes=library(); Trie a(13),b(11);
 int targets=0;
 for(auto&m:universe(8,8,"2222")){a.insert(m.init,f,1);b.insert(m.init,g,-1);targets+=m.mass;}
 assert(targets==614656&&a.leaves.size()==38824);
 const auto& ta=a;const auto& tb=b;
 long long total=0,hit=0,other=0,calls=0;set<tuple<int,W,W>> pairs;
 #pragma omp parallel for schedule(dynamic,1) reduction(+:total,hit,other,calls)
 for(int i=0;i<(int)shapes.size();i++){
    auto&x=shapes[i];if(x.w!=*min_element(x.rot.begin(),x.rot.end()))continue;
    for(auto&y:shapes){
      int q=orbit(x,y);if(!q)continue;
      total+=q*x.names.size()*y.names.size();
      auto key=Trie::add(profile(pack(x.w,y.w)),0);
      auto it=ta.maps[0].find(key);if(it==ta.maps[0].end())continue;
      int start=it->second;assert(start==tb.maps[0].at(key));
      hit+=q*x.names.size()*y.names.size();
      for(auto&A:x.names)for(auto&B:y.names){
         W w=pack(A,B);if(load(w)==0x2222)continue;
         other+=q;calls++;
         int j=ta.find(w,start,f,1),k=tb.find(w,start,g,-1);
         if(j>=0||k>=0){
             W rep=canon(w);
             #pragma omp critical
             {
                if(j>=0)pairs.emplace(1,a.leaves[j],rep);
                if(k>=0)pairs.emplace(-1,b.leaves[k],rep);
             }
         }
      }
    }
 }
 assert(total==4294967296LL&&hit-other==targets);
 ofstream o(string(argv[1])+"/all8.csv");o<<"sign,target,confounder,load\n";
 for(auto &[s,w,z]:pairs)o<<s<<","<<hx(w)<<","<<hx(z)<<","<<wname(load(z))<<"\n";
 cerr<<"word count "<<total<<" match O0 "<<hit<<" other "<<other<<" calls "<<calls<<" pairs "<<pairs.size()<<endl;
}
