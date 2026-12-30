// Iterative refinement. Each class is split by two exact records at a time.
// Each row stores before-I occupancy up to rotation, a sorted list of masks, and optionally |E|.
#include "../raw/audit/coordinates.h"
string canonical(const string& s){
 string m=s;
 for(int i=1;i<(int)s.size();++i)m=min(m,s.substr(i)+s.substr(0,i));
 return m;
}
string obs(State a,bool clocks){
 int n=a.len; string m(n,0),g(n,0);
 for(int i=0;i<6;i++){
   int c=a.c[i];
   m[a.x[i]]|=((c&1)+2*(c&2))<<(i>=3);
   g[a.x[i]]|=1<<(i>=3);
 }
 int E=0;
 for(int i=0;i<n;i++){
   E+=g[i]==3&&m[i]!=12;
   E+=m[i]==8&&m[(i+1)%n]==4;
 }
 sort(m.begin(),m.end());
 string rec=char(n)+canonical(g)+m;
 if(clocks)rec+=char(E);
 int n2=a.len;a.step(1);rec+=char(3+a.len-n2);
 return rec;
}
struct Entry{State x,y;int id;};
void run(int N,bool clocks,ofstream& totals){
 vector<Entry> v;
 for(int n=3;n<=N;n++)
 for(int u=1;u<n;u++)for(int w=u+1;w<n;w++)
 for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)for(int k=j+1;k<n;k++)
 for(int f=0;f<729;f++){
    State a{n,{0,u,w,i,j,k},{}};int q=f;
    for(int& x:a.c){x=q%3+1;q/=3;}
    string z=a.word();
    if(z>=z.substr(u)+z.substr(0,u)&&z>=z.substr(w)+z.substr(0,w))v.push_back({a,a,(int)v.size()});
 }
 int count=v.size();
 assert(count==(N==9?1051254:2101014));
 vector<string> src;
 for(auto &e:v)src.push_back(canonical(e.x.word()));
 vector<int> g={0,count};
 for(int h=1;h<=20;h++){
  using R=pair<string,int>;
  vector<R> r(v.size());
  #pragma omp parallel for schedule(dynamic,512)
  for(int i=0;i<(int)v.size();i++){
    auto& e=v[i]; e.y.step(-1);
    r[i]={obs(e.x,clocks)+obs(e.y,clocks),i}; e.x.step(1);
  }
  vector<Entry> w;
  vector<int> q={0};
  for(int c=1;c<(int)g.size();c++){
    sort(r.begin()+g[c-1],r.begin()+g[c]);
    for(int i=g[c-1],j;i<g[c];i=j){
     j=i+1;while(j<g[c]&&r[j].first==r[i].first)++j;
     if(j==i+1)continue;
     for(int k=i;k<j;k++)w.push_back(v[r[k].second]);
     q.push_back(w.size());
    }
  }
  v.swap(w);g.swap(q);
  totals<<N<<','<<clocks<<','<<h<<','<<count<<','<<v.size()<<','<<g.size()-1<<endl;
  if(h==20){
   string file="results/front_"+to_string(N)+"_"+to_string(clocks)+".csv";
   ofstream tail(file);tail<<"class,word\n";
   for(int c=1;c<(int)g.size();c++)
    for(int i=g[c-1];i<g[c];i++)tail<<c<<','<<src[v[i].id]<<'\n';
  }
 }
}
int main(){
 ofstream totals("results/radii.csv");
 totals<<"Nmax,clock,h,starts,ambiguous,groups\n";
 for(int N:{9,10})for(bool c:{true,false})run(N,c,totals);
}
