#include "scan8.hpp"
int main(int argc,char**argv){
 assert(argc==4);int lo=stoi(argv[1]),hi=stoi(argv[2]);assert(lo>=3&&hi<=8);
 setup();ifstream f("direct.csv");string s;getline(f,s);vector<L> laws;
 while(getline(f,s)){if(s.empty())continue;laws.push_back(rule(s.substr(0,16)));}
 assert(laws.size()==9);
 ofstream out(argv[3]);out<<"N,load,words,rotation_classes,goals,mirror_example,law,past,future,loop,x,y\n";
 for(int n=lo;n<=hi;n++){
   vector<array<int,4>> sectors;
   int m=n;
   for(int i=0;i<=m;i++)for(int j=0;j<=m;j++)for(int k=0;k<=m;k++)for(int l=0;l<=m;l++){
      
      if(i+j+k+l!=8 || min({i,j,k,l})>0||i+k==0||j+l==0)continue;sectors.push_back({i,j,k,l});
   }
   vector<string> lines(sectors.size());
   #pragma omp parallel for schedule(dynamic)
   for(int ii=0;ii<(int)sectors.size();ii++){
       auto load=sectors[ii];auto v=domain_for(n,load,false);
       vector<W> targets;int mirrors=0,total=0;string mirror_example="";
       for(auto&u:v){
           total+=u.mass;
           W m=rotmin(mirror(u.w));targets.push_back(min(u.w,m));
           if(load[0]==load[1]&&load[2]==load[3]&&m!=u.w){
             mirrors++;if(mirror_example.empty())mirror_example=hx(u.w);
           }
       }
       assert(!(mirrors&1));
       ostringstream o;
       for(auto p:laws){
          auto a=scan(v,targets,p,-1);
          auto b=a.t? a:scan(v,targets,p,1);
          assert(!b.t||!a.depth);
          o<<n<<","<<load[0]<<load[1]<<load[2]<<load[3]<<","<<total<<","<<v.size()<<","<<v.size()-mirrors/2<<","<<mirror_example<<","<<code(p)<<","<<a.depth<<","<<b.depth<<","<<b.t<<","<<b.x<<","<<b.y<<"\n";
       }
       lines[ii]=o.str();
   }
   for(auto&x:lines)out<<x;
   out.flush();cerr<<"N="<<n<<" sectors "<<lines.size()<<endl;
 }
}
