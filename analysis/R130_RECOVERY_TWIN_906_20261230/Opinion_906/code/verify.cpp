// Coordinate implementation of the impulse, exhaustive verification of the 72 pairs,
// and verification of the starting point for each inductive certificate.
#include "../raw/audit/coordinates.h"
vector<string> fields(string line){
 if(!line.empty()&&line.back()=='\r')line.pop_back();
 istringstream s(line);string t;vector<string> result;
 while(getline(s,t,','))result.push_back(t);
 return result;
}
State parse(string w){
 State z{};z.len=w.size();int a=0,b=3;
 for(int i=0;i<z.len;i++){
  int m=stoi(w.substr(i,1),nullptr,16);
  for(int j=0;j<2;j++)if((m>>j)&5){
   int h=j?b++:a++; z.x[h]=i;z.c[h]=((m>>j)&1)+((m>>(j+1))&2);
  }
 }
 assert(a==3&&b==6&&z.word()==w);return z;
}
int isolated(State& z,int k){
 int num=0,res=0;
 for(int j=0;j<6;j++){
  bool away=true;
  for(int i=0;i<6;i++)if(i!=j){
    int d=abs(z.x[j]-z.x[i]);if(d<=1||d==z.len-1)away=false;
  }
  if(away){
    num++;res=(j<3?1:2)*(z.c[j]==1?1:z.c[j]==2?4:5);
    z.c[j]=1+(z.c[j]+2+k)%3;
  }
 }
 assert(num<=1);return res;
}
int main(int argc,char**argv){
 bool more=argc>1;
 ifstream f("results/anon.csv");string l;getline(f,l);int count=0;
 while(getline(f,l)){
  auto v=fields(l);int s=stoi(v[5]);
  State a=parse(v[0]),b=parse(v[1]);int n=0;
  while(true){
    int i=isolated(a,1),j=isolated(b,1);assert(i==j);
    if(i){assert(stoi(v[8].substr(1,1),nullptr,16)==i);break;}
    a.step(s);b.step(s);n++;assert(n<=1);
  }
  assert(n==stoi(v[7]));
  for(int d:{1,-1}){
   State x=a,y=b;int h=0;
   while(x.len==y.len){x.step(d);y.step(d);h++;assert(h<=10);}
   assert(h==stoi(v[d==1?9:10]));
  }
  count++;
 }
 assert(count==144);
 ifstream p(more?"results/full_affine.csv":"results/affine.csv");getline(p,l);
 ofstream out(more?"results/full_coordinates.csv":"results/coordinates.csv");out<<"word,sign,t,n,positions,colors\n";
 int total=0;
 while(getline(p,l)){
   auto v=fields(l);State z=parse(v[2]);int s=stoi(v[3]),t0=stoi(v[7]),t1=t0+stoi(v[10]);
   for(int t=0;t<=t1;t++){
    if(t==t0||t==t1){
      State a=z;
      if(s<0){a.L(-1);a.Q(-1);}
      out<<v[2]<<','<<s<<','<<t<<','<<a.len<<',';
      for(int j=0;j<6;j++)out<<(j?" ":"")<<(s*(a.x[j]-a.x[3])+a.len)%a.len;
      out<<',';
      for(int c:a.c)out<<c;
      out<<'\n';total++;
    }
    z.step(s);
   }
 }
 assert(total==(more?384:40));
 cout<<"Coordinate verification OK: "<<count<<" signed waits, "<<total<<" affine boundaries.\n";
}
