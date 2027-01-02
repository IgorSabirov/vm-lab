#include "sides.hpp"
R findstep(R start,int s,int e,int n,const States& target){
 States q;int peak=0;assert(generate(s,e,n,{start},q,peak));
 bool found=false; R best={};
 for(auto z:q){
  if(found && norm(z).str()>=best.str())continue;
  for(int j=0;j<z.n;j++){
   if(target.count(rotateR(z,j))){found=true;best=norm(z);break;}
  }
 }
 assert(found);return best;
}
int main(int argc,char **argv){
 ifstream in(argv[1]);string l;getline(in,l);int i=0;
 int j,t;string m;map<int,pair<int,string>> sel;while(cin>>j>>t>>m)sel[j]={t,m};
 cout<<"row,phase,T,price,plan"<<endl;
 while(getline(in,l)){
   if(!sel.count(++i))continue;
   istringstream f(l);string a[6];for(auto&q:a)getline(f,q,',');
   R x=R::parse(a[3]),y=R::parse(a[4]),orig=y;
   int t=sel[i].first;R mid=R::parse(sel[i].second);
   int E[144],nx[145],ny[145];
   for(int j=0;j<144;j++){
    auto c=x.cmd(-1),d=y.cmd(-1);assert(c.countE==d.countE);
    nx[j]=x.n;ny[j]=y.n;E[j]=c.countE;x.step(c,-1);y.step(d,-1);
   }
   nx[144]=x.n;ny[144]=y.n;
   vector<States> from(145);vector<R> seq(144);
   assert(nx[t]==ny[t]);int peak=0;
   y=orig;y.step(y.cmd(-1),-1);from[1].insert(y);
   for(int j=2;j<=t;j++)assert(generate(-1,E[j-1],ny[j],from[j-1],from[j],peak));
   seq[t-1]=mid;
   for(int j=t-1;j>=1;j--)seq[j-1]=findstep(seq[j],1,E[j],ny[j],from[j]);
   for(int j=1;j<=t;j++)from[j].clear();
   from[144].insert(x);
   for(int j=143;j>t;j--)assert(generate(1,E[j],nx[j],from[j+1],from[j],peak));
   for(int j=t;j<144;j++)seq[j]=findstep(seq[j-1],-1,E[j],nx[j+1],from[j+1]);
   assert(seq[143]==norm(x));
   int price;string plan=replay(seq,orig,E,price);
   cout<<i<<","<<t<<",144,"<<price<<","<<plan<<endl;
 }
 return 0;
}
