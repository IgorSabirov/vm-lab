// Direct tests in all interior sectors. Borrowed cyclic step and O profile from Join_906.
#include "profile8.hpp"
struct Row { int depth=0,t=0;string x,y;};
Row scan(const domain &v,const vector<W>&target,const L&f,int s){
 L p=s==1?f:inv(f);
 vector<record> rec;
 for(int i=0;i<(int)v.size();i++)rec.push_back({v[i].w,target[i],i,0});
 for(int t=1;t<=40;t++){
   unordered_map<W,int> split; vector<block> gs;
   for(int j=0;j<(int)rec.size();j++){
      auto&r=rec[j];W k;
      if(t>1){
        r.cur=step(r.cur,p,s);
        if(r.cur.size()>=128)return {};
        k=sig(r.cur);k.append((const char*)&r.group,sizeof(int));
      }else k=v[r.source].o;
      auto [i,fresh]=split.try_emplace(move(k),int(gs.size()));
      if(fresh)gs.push_back({j,-1,0});
      r.group=i->second;auto&g=gs[r.group];
      if(!fresh&&rec[g.first].goal!=r.goal)g.flags=1;
      if(t>1 && r.cur.size()==v[r.source].w.size() && rotmin(r.cur)==v[r.source].w){
         if(g.num<0)g.num=j;
         else if(rec[g.num].goal!=r.goal)return {0,t-1,hx(v[rec[g.num].source].w),hx(v[r.source].w)};
      }
   }
   rec.erase(remove_if(rec.begin(),rec.end(),[&](auto&r){return !gs[r.group].flags;}),rec.end());
   if(rec.empty())return {t};
 }
 return {};
}
