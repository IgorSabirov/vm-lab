#include "parts.hpp"
struct H{size_t operator()(const R&v) const noexcept{return ((v.a*8191+v.b)*524287+v.c)*65537+v.d+v.n;}};
bool operator==(const R&v,const R&w){return v.a==w.a&&v.b==w.b&&v.c==w.c&&v.d==w.d&&v.n==w.n;}
R norm(R x){
 int j=0;U m=x.a;
 for(int k=1;k<x.n;k++){
   U t=(x.a>>k)|((x.a&((U(1)<<k)-1))<<(x.n-k));
   if(t<m){m=t;j=k;}
   else if(t==m){R u=rotateR(x,j),v=rotateR(x,k);if(tie(v.b,v.c,v.d)<tie(u.b,u.c,u.d))j=k;}
 }
 return rotateR(x,j);
}
struct Node{R x;int prev;int price=0;};
struct Side{
 vector<Node> nodes;
 int start=0,peak=0;
 unordered_map<R,int,H> ids;
 void initialize(R z){nodes.push_back({norm(z),-1});}
 bool generate(int s,int e,int cap){
  int end=nodes.size();
  ids.clear();
  for(int j=start;j<end;j++){
   R a=nodes[j].x;
   if(s==-1){auto c=a.cmd(-1);if(c.countE!=e)continue;a.I(c);}
   else a.Q(1);
   if(a.n>31||a.n<2)return false;
   a.L(s);
   U pos=a.A()&a.B();
   U m=s==-1?((pos&a.b)|((pos&a.d)<<32)):((pos&a.a)|((pos&a.c)<<32));
   for(U sub=m;;sub=(sub-1)&m){
    R b=a;
    if(s==-1){b.a^=uint32_t(sub);b.c^=sub>>32;b.Q(-1);}
    else{b.b^=uint32_t(sub);b.d^=sub>>32;auto c=b.cmd(1);if(c.countE!=e){if(!sub)break;continue;}b.I(c);}
    R y=norm(b);
    int c=nodes[j].price+pc(sub);
    auto [it,ok]=ids.emplace(y,nodes.size());
    if(ok)nodes.push_back({y,j,c});
    else if(c<nodes[it->second].price)nodes[it->second]={y,j,c};
    if(int(ids.size())>cap)return false;
    if(!sub)break;
   }
  }
  start=end;peak=max(peak,int(ids.size()));return true;
 }
};
string replay(vector<R> desired, R y,int *E,int& price){
 string s="";price=0;
 for(int i=0;i<int(desired.size());i++){
  auto c=y.cmd(-1);assert(c.countE==E[i]);y.I(c);y.L(-1);
  U pos=y.A()&y.B();U m=i?((pos&y.b)|((pos&y.d)<<32)):0;
  bool ok=false;R zz;int best=100;U mask=0;
  for(U sub=m;;sub=(sub-1)&m){
   R b=y;b.a^=uint32_t(sub);b.c^=sub>>32;b.Q(-1);
   if(pc(sub)<best&&norm(b)==desired[i]){
    best=pc(sub);mask=sub;zz=b;ok=true;
   }
   if(!sub)break;
  }
  assert(ok);y=zz;
  if(mask){price+=best;s+=to_string(i)+"@";
   for(U p=mask;p;p&=p-1){int h=__builtin_ctzll(p);s+=to_string(h%32)+(h<32?"A":"B");}
   s+="/";
  }
 }
 return s;
}
int main(int argc,char **argv){
 assert(argc>=5);int T=atoi(argv[2]),h=atoi(argv[3]),cap=atoi(argv[4]);int row=0;
 ifstream in(argv[1]);string l;getline(in,l);set<int>sel;int j;while(cin>>j)sel.insert(j);
 cout<<"row,T,cut,cap,left,right,verdict,edits,plan"<<endl;
 while(getline(in,l)){
  if(!sel.count(++row))continue;
  istringstream f(l);string a[6];for(auto&q:a)getline(f,q,',');
  R x=R::parse(a[3]),y=R::parse(a[4]),orig=y;
  int E[80];
  for(int i=0;i<T;i++){auto c=x.cmd(-1);E[i]=c.countE;x.step(c,-1);}
  y.step(y.cmd(-1),-1);
  Side left,right;left.initialize(y);right.initialize(x);int verdict=0;
  for(int i=1;i<h;i++)if(!left.generate(-1,E[i],cap)){verdict=-1;break;}
  if(!verdict)for(int i=T-1;i>=h;i--)if(!right.generate(1,E[i],cap)){verdict=-2;break;}
  int cost=0;string plan;
  int lowest=INT_MAX;
  if(!verdict)for(int i=left.start;i<int(left.nodes.size());i++){
   auto it=right.ids.find(left.nodes[i].x);
   if(it==right.ids.end())continue;
   int combined=left.nodes[i].price+right.nodes[it->second].price;
   if(combined>=lowest)continue;
   lowest=combined;
   vector<R> seq;
   for(int z=i;z>=0;z=left.nodes[z].prev)seq.push_back(left.nodes[z].x);
   reverse(seq.begin(),seq.end());
   for(int z=right.nodes[it->second].prev;z>=0;z=right.nodes[z].prev)seq.push_back(right.nodes[z].x);
   assert(int(seq.size())==T);
   plan=replay(seq,orig,E,cost);verdict=1;assert(cost==lowest);
  }
  cout<<row<<","<<T<<","<<h<<","<<cap<<","<<left.peak<<","<<right.peak<<","<<verdict<<","<<cost<<","<<plan<<endl;
 }
}
