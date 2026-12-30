// Finish two sectors whose second orientation requires more than 40 slices.
#include "extended.hpp"
int main(){
 setup();ifstream f("direct.csv");string s;getline(f,s);vector<L> laws;
 while(getline(f,s)){if(s.empty())continue;laws.push_back(rule(s.substr(0,16)));}
 assert(laws.size()==9);
 cout<<"load,law,past,future\n";
 for(string w:{"2213","2231"}){
   auto d=domain_for(8,{2,2,w[2]-48,w[3]-48},false);vector<W> targets;
   for(auto &x:d)targets.push_back(canon(x.w));
   for(auto &p:laws){
      auto a=scan(d,targets,p,-1);
      if(!a.depth)continue;
      auto b=scan(d,targets,p,1);
      if(b.depth)cout<<w<<","<<code(p)<<","<<a.depth<<","<<b.depth<<"\n";
   }
 }
}
