#define main original_main
#include "run.cpp"
#undef main
#include <map>
// Translation and cyclic list origin do not affect the deterministic selectors.
vector<int> key(const Ring&r,int phase){
 int j=min_element(r.begin(),r.end(),[](auto&a,auto&b){return lexp(a.p,b.p);})-r.begin();auto o=r[j].p;
 vector<int> v{phase};for(size_t k=0;k<r.size();k++){auto a=r[(j+k)%r.size()];v.insert(v.end(),{a.p.x-o.x,a.p.y-o.y,a.p.z-o.z,a.w});}return v;
}
int main(){
 ofstream out("cycle_certificates.csv");out<<"word,policy,first_repeat,period,first_block\n";
 for(Policy pol:{FREE,FIXED})for(int id=0;id<65536;id++){
   Ring r={{{0,0,0},id>>12},{{1,1,0},(id>>8)&15},{{1,0,1},(id>>4)&15},{{0,1,1},id&15}};
   map<vector<int>,int> seen;int phase=0,repeat=-1,per=0,dead=0;
   for(int t=0;t<=50;t++){
      auto res=seen.emplace(key(r,phase),t);
      if(!res.second){repeat=t;per=t-res.first->second;break;}
      if(t==50)break;
      auto v=choices(r,pol);if(v.empty()){dead=t+1;break;}
      r=Q(v[0],phase);phase=1-phase;
   }
   out<<id<<','<<(pol==FREE?"free":"fixed")<<','<<repeat<<','<<per<<','<<dead<<'\n';
 }
}
