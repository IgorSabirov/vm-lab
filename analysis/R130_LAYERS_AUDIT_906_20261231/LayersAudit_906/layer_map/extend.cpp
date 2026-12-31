#include "parts.hpp"
int backptr[145][59049],costs[2][59049];
U altered[145][59049];
string print_actions(int t,U m){
 string s=to_string(t)+"@";
 for(;m;m&=m-1){int k=__builtin_ctzll(m);s+=to_string(k%32)+(k<32?"A":"B");}
 return s+"/";
}
int main(int argc,char **argv){
 build();assert(argc==3);
 string line,fn=argv[1];ifstream in(fn);getline(in,line);
 int row=0;set<int>failed;ifstream tab(argv[2]);getline(tab,line);
 while(getline(tab,line)){istringstream s(line);string f[3];for(auto&j:f)getline(s,j,',');if(f[2]=="-1")failed.insert(stoi(f[0]));}
 cout<<"row,minimum,edits72,plan72,size72,edits144,plan144,size144,stable\n";
 while(getline(in,line)){
  ++row;if(!failed.count(row))continue;
  istringstream inp(line);string f[7];for(auto&j:f)getline(inp,j,',');
  int B=stoi(f[5]);R x=R::parse(f[3]),y=R::parse(f[4]),orig=y;
  int id=code(y);vector<int> current={id},other;costs[0][id]=1;
  cout<<row<<","<<B;bitset<59049> last;
  for(int t=0;t<144;t++){
   auto C=y.cmd(-1);auto A=costs[t%2],D=costs[1-t%2];other.clear();
   for(int a:current){
    R z=decode(y,a);int k=A[a];A[a]=0;
    if(!z.cmd(-1).same(C))continue;
    z.I(C);z.L(-1);U pos=z.A()&z.B();
    U mask=t?((pos&z.b)|((pos&z.d)<<32)):0;
    for(U sub=mask;;sub=(sub-1)&mask){
     int c=k+pc(sub);R v=z;v.a^=uint32_t(sub);v.c^=sub>>32;v.Q(-1);
     int b=code(v);
     if(!D[b]||c<D[b]){
      if(!D[b])other.push_back(b);
      D[b]=c;backptr[t+1][b]=a;altered[t+1][b]=sub;
     }
     if(!sub)break;
    }
   }
   y.step(C,-1);current.swap(other);
   if((t+1)%72)continue;
   assert(y.rot(orig));int best=-1,who=-1;
   int shift=(y.str()+y.str()).find(orig.str());bitset<59049> now;
   for(int a:current){
    R z=decode(y,a);now.set(code(rotateR(z,shift)));
    int k=costs[0][a]-1;
    if((best==-1||k<best)&&z.rot(x))best=k,who=a;
   }
   string plan;
   if(best>=0){
    for(int j=t+1;j>0;--j){
     U u=altered[j][who];if(u)plan=print_actions(j-1,u)+plan;
     who=backptr[j][who];
    }
    assert(who==id);
   }
   cout<<","<<best<<","<<plan<<","<<now.count();
   if(t==143)cout<<","<<(now==last)<<"\n";
   last=now;
  }
  for(int a:current)costs[0][a]=0;
 }
}
