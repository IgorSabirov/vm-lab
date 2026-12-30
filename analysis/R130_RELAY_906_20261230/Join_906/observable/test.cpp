#include "profile.hpp"
string score(const domain &v, const L&p,int dir){
 const L ip=inv(p);const L&guess=dir==1?p:ip;const L&walk=dir==1?ip:p;
 vector<record> rec;rec.reserve(v.size());
 vector<W> goals,forms;
 for(int j=0;j<(int)v.size();j++){
    auto&w=v[j].w;auto u=step(w,guess,dir);
    rec.push_back({w,sig(u),j,0});goals.push_back(geometry(u));forms.push_back(canon(w));
 }
 int best[5]={},mass[5]={};long long area[5]={};
 for(int t=1;t<=20;t++){
    unordered_map<W,int> split;split.reserve(rec.size());vector<block> gs;gs.reserve(rec.size());
    for(int j=0;j<(int)rec.size();j++){
       auto&r=rec[j];W k;
       if(t>1){r.cur=step(r.cur,walk,-dir);k=sig(r.cur);k.append((const char*)&r.group,sizeof(int));}
       else k=v[r.source].o;
       auto [i,fresh]=split.try_emplace(move(k),int(gs.size()));
       if(fresh)gs.push_back({j,0,0});
       r.group=i->second;auto&g=gs[r.group];g.num+=v[r.source].mass;
       if(!fresh){
         auto&x=rec[g.first];
         if(x.goal.size()!=r.goal.size())g.flags|=3;
         else if(x.goal!=r.goal)g.flags|=2;
         if(v[x.source].g!=v[r.source].g)g.flags|=4;
         if(goals[x.source]!=goals[r.source])g.flags|=8;
         if(forms[x.source]!=forms[r.source])g.flags|=16;
       }
    }
    fill(mass,mass+5,0);for(auto&g:gs)for(int k=0;k<5;k++)if(g.flags&(1<<k))mass[k]+=g.num;
    for(int k=0;k<5;k++){area[k]+=mass[k];if(!mass[k]&&!best[k])best[k]=t;}
    rec.erase(remove_if(rec.begin(),rec.end(),[&](auto&r){return !gs[r.group].flags;}),rec.end());
    if(rec.empty())break;
 }
 stringstream a;for(auto x:best)a<<","<<x;for(auto x:area)a<<","<<x;for(auto x:mass)a<<","<<x;return a.str();
}
int main(int argc,char**argv){
 setup();
 ifstream f(argv[1]);string s;getline(f,s);
 vector<L> laws;
 while(getline(f,s)){if(s.empty())continue;auto a=rule(s.substr(s.rfind(',')+1,16));laws.push_back(a);}
 assert(laws.size()==144&&set<L>(laws.begin(),laws.end()).size()==144);
 ofstream g(argv[2]);g<<"n,weights,words,classes,law,dir,N,O,present,next,mask,aN,aO,apresent,anext,amask,zN,zO,zpresent,znext,zmask\n";
 for(int j=3;j<argc;j++){
   int n=argv[j][0]-48;string u=string(argv[j]+1);
   auto d=domain_for(n,{u[0]-48,u[1]-48,u[2]-48,u[3]-48},false);
   int count=0;for(auto&w:d)count+=w.mass;
   cerr<<n<<" "<<u<<" "<<count<<" "<<d.size()<<endl;
   vector<string> rows(288);
   #pragma omp parallel for schedule(dynamic,1)
   for(int i=0;i<288;i++){
      int sign=i%2?-1:1;
      auto a=laws[i/2];
      rows[i]=code(a)+","+to_string(sign)+score(d,a,sign);
   }
   for(auto&r:rows)g<<n<<","<<u<<","<<count<<","<<d.size()<<","<<r<<"\n";
   g.flush();
 }
}
