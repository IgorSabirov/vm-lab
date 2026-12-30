#include "profile.hpp"
string seek(const domain &v,const L&p,int dir){
 L walk=dir==1?inv(p):p;
 vector<record> rec;
 for(int j=0;j<(int)v.size();j++)rec.push_back({v[j].w,canon(v[j].w),j,0});
 for(int t=1;t<=20;t++){
   unordered_map<W,int> split;vector<block> gs;
   for(int j=0;j<(int)rec.size();j++){
     auto&r=rec[j];W k;
     if(t>1){r.cur=step(r.cur,walk,-dir);k=sig(r.cur);k.append((const char*)&r.group,sizeof(int));}
     else k=v[r.source].o;
     auto [i,fresh]=split.try_emplace(move(k),int(gs.size()));
     if(fresh)gs.push_back({j,0,0});
     r.group=i->second;auto&g=gs[r.group];
     if(!fresh&&rec[g.first].goal!=r.goal)g.flags=1;
   }
   rec.erase(remove_if(rec.begin(),rec.end(),[&](auto&r){return !gs[r.group].flags;}),rec.end());
   if(rec.empty())return "";
 }
 for(int j=0;j<(int)rec.size();j++)for(int k=0;k<j;k++) {
    auto&x=rec[j]; auto&y=rec[k];if(x.group!=y.group||x.goal==y.goal)continue;
    W a=v[x.source].w,b=v[y.source].w,u=a,w=b;
    for(int t=1;t<=200;t++){
      u=step(u,walk,-dir);w=step(w,walk,-dir);
      if(u.size()>=120||w.size()>=120||u.size()!=w.size()||sig(u)!=sig(w))break;
      if(rotmin(u)==a&&rotmin(w)==b)return hx(a)+","+hx(b)+","+to_string(t);
    }
 }
 return "";
}
int main(int argc,char**argv){
 setup();ifstream f(argv[1]);string s;getline(f,s);vector<L> laws;
 while(getline(f,s)){if(s.empty())continue;laws.push_back(rule(s.substr(s.rfind(',')+1,16)));}
 vector<string> lines(laws.size());
 for(int n : {3,4,8}){
    auto v=domain_for(n,{2,2,2,2},false);
    #pragma omp parallel for schedule(dynamic,1)
    for(int i=0;i<(int)laws.size();i++){
        if(!lines[i].empty())continue;
        for(int dir:{1,-1}){
           auto z=seek(v,laws[i],dir);
           if(!z.empty()){lines[i]=code(laws[i])+","+to_string(n)+","+to_string(-dir)+","+z;break;}
        }
    }
    cerr<<n<<" no cycle pair "<<count(lines.begin(),lines.end(),"")<<endl;
 }
 ofstream g(argv[2]);g<<"law,N,walk,x,y,return\n";
 int excluded=0;
 for(int i=0;i<(int)laws.size();i++)if(!lines[i].empty()){g<<lines[i]<<"\n"; excluded++;}
 else{
    auto p=laws[i];cerr<<code(p)<<endl;
    for(int a:{1,2}) {
       auto items=domain_for(6,{a,a,3-a,3-a},false);
       for(int dir:{1,-1}){auto z=seek(items,p,dir);cerr<<"check "<<a<<" "<<-dir<<" "<<z<<endl;}
    }
 }
 assert(excluded==143);
}
