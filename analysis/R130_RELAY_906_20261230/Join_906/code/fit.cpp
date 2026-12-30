#include "word.hpp"
// Compare all J scalars via exponent vectors divided by their own lengths.
vector<string> fields(const string&s,char sep=','){
 string u;istringstream z(s);vector<string> v;while(getline(z,u,sep))v.push_back(u);return v;
}
struct Obs{int n;vector<Val> j;};
Obs readobs(string s){
 auto a=fields(s,' ');Obs z{(int)a.size(),{}};
 for(auto &x:a){
  Val e{};int sign=1;
  for(auto q:fields(x,'/')){
    __int128 r=0;for(char c:q){assert(isdigit(c)&&q.size()<=37);r=r*10+c-'0';}
    assert(r>0);
    for(int i=0;i<31 && r>1;i++)while(r%P[i]==0){e[i]+=sign;r/=P[i];}
    assert(r==1);sign=-sign;
  }
  z.j.push_back(e);
 }
 return z;
}
array<int,3> score(W w,const Obs&t){
 int n=w.size();Pro z(w);Val e=z.at(w,0);bool zero=true,all=n==t.n;
 for(int i=0;i<31;i++)if(e[i]*t.n!=t.j[0][i]*n)zero=false;
 all&=zero;for(int j=1;j<n&&all;j++)all=z.at(w,j)==t.j[j];
 return {n==t.n,zero,all};
}
using Bits=bitset<144>;
int main(int argc,char**argv){
 assert(argc==2);string out=string(argv[1])+"/";init();
 ifstream a(out+"candidates.csv"),b("inputs/G_histories.csv"),c("inputs/G_profiles.csv");
 vector<L> ruleset;string s;getline(a,s);Bits all,mem,flex,clock;
 int choice=-1;
 while(getline(a,s)){
  auto q=fields(s);int i=ruleset.size();all.set(i);ruleset.push_back(rule(q[4]));
  if(q[5]=="1")mem.set(i);
  if(q[6]=="1")flex.set(i);
  if(q.back()=="1")clock.set(i);
 }
 assert(ruleset.size()==144 && (flex&clock).count()==1);
 for(int i=0;i<144;i++)if((flex&clock)[i])choice=i;
 vector<Obs> obs;getline(c,s);
 while(getline(c,s)){
  auto q=fields(s);assert(stoi(q[0])==(int)obs.size());obs.push_back(readobs(q[1]));
 }
 vector<string> tasks={"N","J0","O"};vector<Bits> whole(9,all);getline(b,s);
 ofstream det(out+"one_step.csv"),stats(out+"summary.csv");
 det<<"mask,Rplus,Nplus,Rminus,Nminus";
 for(auto t:tasks)det<<","<<t<<"+,"<<t<<"-,"<<t<<"both,"<<t<<"_withMemory";
 det<<"\n";int count=0;
 vector<int> alone(9),withmem(9);
 while(getline(b,s)){
   count++;auto q=fields(s);W w=readword(q[0]);int l=stoi(q[8]),r=stoi(q[6]);
   auto rational=[](const Val&v){unsigned long long a=1,b=1;for(int j=0;j<31;j++)for(int k=0;k<abs(v[j]);k++){auto& r=(v[j]>0?a:b);assert(r<=ULLONG_MAX/P[j]);r*=P[j];}return to_string(a)+"/"+to_string(b);};
   det<<q[0]<<","<<rational(obs[l].j[0])<<","<<obs[l].n<<","<<rational(obs[r].j[0])<<","<<obs[r].n;
   Bits match[9];W u=Q(interact(w),1);
   for(int i=0;i<144;i++){
     auto x=score(color(u,ruleset[i]),obs[l]),y=score(step(w,inv(ruleset[i]),-1),obs[r]);
     for(int j=0;j<3;j++){match[3*j][i]=x[j];match[3*j+1][i]=y[j];match[3*j+2][i]=x[j]&&y[j];}
   }
   for(int j=0;j<9;j++){
     whole[j]&=match[j];assert(match[j][choice]);alone[j]+=match[j].count()==1;withmem[j]+=(match[j]&mem).count()==1;
     det<<","<<match[j].count();if(j%3==2)det<<","<<(match[j]&mem).count();
   }det<<"\n";
 }
 assert(count==27783);
 stats<<"metric,sign,all_inputs,with_memory,with_flex,with_E,single_input_cases,single_input_cases_memory\n";
 for(int j=0;j<9;j++)stats<<tasks[j/3]<<","<<vector<string>{"+","-","both"}[j%3]<<","<<whole[j].count()<<","<<(whole[j]&mem).count()<<","<<(whole[j]&flex).count()<<","<<(whole[j]&clock).count()<<","<<alone[j]<<","<<withmem[j]<<"\n";
 assert(whole[5].count()==1);ofstream t(out+"fit.txt");for(int i=0;i<144;i++)if(whole[5][i])t<<code(ruleset[i])<<"\n";
}
