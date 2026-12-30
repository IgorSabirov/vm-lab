#include "scan.hpp"
int main(int argc,char**argv){
 setup();ifstream f("direct.csv");string s;getline(f,s);vector<L> laws;
 while(getline(f,s)){if(s.empty())continue;laws.push_back(rule(s.substr(0,16)));}
 assert(laws.size()==9);
 cout<<"N,S,min,loads,words,rotation_classes,goals,law,past,future,loop,x,y\n";
 for(int n=3;n<=8;n++)for(int wt=4;wt<=(n<=6?8:n);wt++)for(int mn:{1,0}){
   if(mn==0&&!(wt==5&&n<=6))continue;
   domain v;int loads=0,total=0,mirrors=0;
   for(int i=mn;i<=n;i++)for(int j=mn;j<=n;j++)for(int k=mn;k<=n;k++)for(int l=mn;l<=n;l++){
      if(i+j+k+l!=wt||!i&&!k||!j&&!l)continue;
      loads++;
      auto q=domain_for(n,{i,j,k,l},false);v.insert(v.end(),make_move_iterator(q.begin()),make_move_iterator(q.end()));
   }
   vector<W> targets;
   for(auto&u:v){total+=u.mass;W m=rotmin(mirror(u.w));targets.push_back(min(u.w,m));mirrors+=m!=u.w;}
   assert(!(mirrors&1));cerr<<n<<" "<<wt<<" "<<mn<<" "<<v.size()<<endl;
   for(auto p:laws){
        auto a=scan(v,targets,p,-1);
        auto b=a.t? a:scan(v,targets,p,1);
        assert(!b.t||!a.depth);
        cout<<n<<","<<wt<<","<<mn<<","<<loads<<","<<total<<","<<v.size()<<","<<v.size()-mirrors/2<<","<<code(p)<<","<<a.depth<<","<<b.depth<<","<<b.t<<","<<b.x<<","<<b.y<<"\n";
   }
   cout.flush();
 }
}
