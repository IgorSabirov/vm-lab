// Independent closure: byte strings, scalar rewrites. No list of target
// recolourings and no bitplanes. Follow EVERY reachable terminal directly.
#define main unused_pairs
#include "../synch/pair.cpp"
#undef main
#include <sstream>
W canonical(W a){
 W b=a+a;
 for(int k=1;k<int(a.size());k++)a=min(a,b.substr(k,a.size()));
 return a;
}
int index3(const W&a){
 int h=0;
 constexpr int digit[]={0,0,0,0,1,2};
 for(int c:a){
   if(c&5)h=3*h+digit[c&5];
   if(c&10)h=3*h+digit[(c&10)>>1];
 }
 return h;
}
struct Phase{ W in; Obs check; vector<Patch> b;};
struct Data{string w;vector<Phase> v;int turn;};
struct Stats{long nodes=0,term=0,edges=0;map<int,int> minima;};
Stats calculate(const Data&data, int sign, bool strict){
 auto &v=data.v;int P=v.size();Stats res;
 vector<vector<pair<int,W>>> pending(1);
 vector<unsigned char> closed(59049*P);
 for(int i=0;i<P;i++)pending[0].push_back({i,v[i].in});
 for(int z=0;z<(int)pending.size();z++){
  for(size_t j=0;j<pending[z].size();j++){
    auto [p,y]=move(pending[z][j]);
    int id=p*59049+index3(y);
    if(closed[id])continue;
    closed[id]=1;res.nodes++;
    W orig=y;
    Obs c=rewrite(y,sign);
    if(c.action!=v[p].check.action){
      res.term++;
      if(c.e!=v[p].check.e)continue;
      int h=1;
      for(;;h++){
        if(sign>0)shift(y,1);
        turn(y);
        if(sign<0)shift(y,-1);
        if(h%P==0 && rotation(y,orig)>=0){res.minima[z]++; break;}
        assert(h<720);
        if(rewrite(y,sign).e!=v[(p+h)%P].check.e)break;
      }
      continue;
    }
    assert(c.e==v[p].check.e);
    if(sign>0)shift(y,1);
    vector<Patch> change;turn(y,&change);
    if(strict){
      auto &b=v[p].b;
      change.erase(remove_if(change.begin(),change.end(),[&](Patch a){
        for(auto f:b)if(f.at==a.at && f.mask==a.mask)return false;
        return true;
      }),change.end());
    }
    int q=(p+1)%P;
    for(int bits=0;bits<(1<<change.size());bits++){
      W r=y;
      for(unsigned k=0;k<change.size();k++)if(bits>>k&1){
        auto [i,m,c]=change[k];r[i]=(r[i]&~m)|c;
      }
      if(sign<0)shift(r,-1);
      if(q==0)rotate(r.begin(),r.begin()+data.turn,r.end());
      int next=z+__builtin_popcount(bits);
      if(next>=int(pending.size()))pending.resize(next+1);
      pending[next].push_back({q,move(r)});res.edges++;
    }
  }
  vector<pair<int,W>>().swap(pending[z]);
 }
 return res;
}
int main(int argc,char**argv){
 bool strict=argc>1;
 cout<<"dir,orbit,visited,stopped,edges";
 for(int i=0;i<=10;i++)cout<<",m"<<i;
 cout<<"\n";
 for(int d:{1,-1}){
   prepare(d);
   ifstream f("inputs/G3.csv");string s;getline(f,s);map<W,int> seen;vector<Data> O;
   while(getline(f,s)){
     string w=s.substr(0,24);
     W x=dec(w);if(d<0){turn(x);shift(x,-1);}
     if(seen.count(canonical(x)))continue;
     W init=x;Data a={w,{},0};
     do{
       seen[canonical(x)]=1;Phase p;p.in=x;p.check=rewrite(x,d);
       if(d>0)shift(x,1);
       turn(x,&p.b);
       if(d<0)shift(x,-1);
       a.v.push_back(p);
     }while(rotation(x,init)<0);
     a.turn=rotation(x,init);O.push_back(move(a));
   }
   assert(O.size()==734);
   vector<Stats> res(O.size());
   #pragma omp parallel for schedule(dynamic)
   for(int i=0;i<int(O.size());i++)res[i]=calculate(O[i],d,strict);
   for(size_t i=0;i<O.size();i++){
    auto &r=res[i];cout<<d<<","<<O[i].w<<","<<r.nodes<<","<<r.term<<","<<r.edges;
    for(int k=0;k<=10;k++)cout<<","<<r.minima[k];
    assert(r.minima.rbegin()->first<=10);cout<<"\n";
   }
 }
}
