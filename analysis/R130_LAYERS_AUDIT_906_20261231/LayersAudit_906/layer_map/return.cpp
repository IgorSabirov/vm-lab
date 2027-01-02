// Stay on the Y occupancy schedule, including its command addresses. Same inverse sign.
#include "parts.hpp"
int backptr[73][59049],costs[2][59049];
U altered[73][59049];
string print_actions(int t,U m){
 string s=to_string(t)+"@";
 for(;m;m&=m-1){int k=__builtin_ctzll(m);s+=to_string(k%32)+(k<32?"A":"B");}
 return s+"/";
}
int main(int argc,char **argv){
 build();assert(argc>=2);
 string line,fn=argv[1];ifstream in(fn);getline(in,line);
 int row=0,groups[11]={},wins[11]={};long transitions=0;
 cout<<"row,minimum,edits,plan\n";
 while(getline(in,line)){
  ++row;istringstream inp(line);string f[7];for(auto&j:f)getline(inp,j,',');
  int B=stoi(f[5]);if(f[0]!="-1"||B<2)continue;
  if(argc>2 && B>atoi(argv[2]))continue;
  R x=R::parse(f[3]),y=R::parse(f[4]),orig=y;
  groups[B]++;
  int id=code(y);
  vector<int> current={id},other;
  costs[0][id]=1;
  for(int t=0;t<72;t++){
   auto C=y.cmd(-1);
   auto A=costs[t%2],D=costs[1-t%2];
   other.clear();
   for(int a:current){
    R z=decode(y,a);int k=A[a];A[a]=0;
    if(!z.cmd(-1).same(C))continue;
    z.I(C);z.L(-1);U pos=z.A()&z.B();
    U mask=t&&k<=B?((pos&z.b)|((pos&z.d)<<32)):0;
    for(U sub=mask;;sub=(sub-1)&mask){
     int c=k+pc(sub);
     if(c<=B+1){
      transitions++;
      R v=z;v.a^=uint32_t(sub);v.c^=sub>>32;v.Q(-1);
      int b=code(v);
      if(!D[b]||c<D[b]){
       if(!D[b])other.push_back(b);
       D[b]=c;backptr[t+1][b]=a;altered[t+1][b]=sub;
      }
     }
     if(!sub)break;
    }
   }
   y.step(C,-1);current.swap(other);
  }
  assert(y.rot(orig));int best=-1,who=-1;
  for(int a:current){
   int k=costs[0][a]-1;
   if((best==-1||k<best)&&decode(y,a).rot(x))best=k,who=a;
   costs[0][a]=0;
  }
  string plan;
  if(best>=0){
   wins[B]++;
   for(int t=72;t>0;--t){
    U u=altered[t][who];
    if(u)plan=print_actions(t-1,u)+plan;
    who=backptr[t][who];
   }
   assert(who==id);
  }
  cout<<row<<","<<B<<","<<best<<","<<plan<<"\n";
  if(!(row%5000))cerr<<"processed "<<row<<" transitions "<<transitions<<"\n";
 }
 for(int i=2;i<=10;i++)cerr<<i<<" "<<wins[i]<<"/"<<groups[i]<<"\n";cerr<<transitions<<" transitions\n";
}
