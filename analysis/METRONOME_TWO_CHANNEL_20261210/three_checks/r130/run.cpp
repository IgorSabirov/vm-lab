// Exact geometry and labels of one oriented FCC ring, modulo cyclic list origin.
// Names evolve bijectively conditional on an interaction placement and never enter its decisions.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;
struct P {int x,y,z; bool operator==(const P&o)const{return x==o.x&&y==o.y&&z==o.z;}};
bool lexp(P a,P b){return array<int,3>{a.x,a.y,a.z}<array<int,3>{b.x,b.y,b.z};}
int ht(P p){return p.x+p.y+p.z;}
bool rankp(P a,P b){return ht(a)!=ht(b)?ht(a)<ht(b):lexp(a,b);}
struct Node{P p;int w;bool operator==(const Node&o)const{return p==o.p&&w==o.w;}};
using Ring=vector<Node>;
enum Policy{ALL,HEIGHT,FREE,FIXED};
bool neighbor(P a,P b){int x=a.x-b.x,y=a.y-b.y,z=a.z-b.z;return x*x+y*y+z*z==2;}
vector<P> faces(P p,P q){
 vector<P> a;if(!neighbor(p,q)) return a;
 for(int i=-1;i<=1;i++)for(int j=-1;j<=1;j++)for(int k=-1;k<=1;k++)if(i*i+j*j+k*k==2){
   P u{p.x+i,p.y+j,p.z+k};if(neighbor(q,u))a.push_back(u);}
 return a;
}
bool occupied(const Ring&r,P p){return any_of(r.begin(),r.end(),[&](Node n){return n.p==p;});}
bool merge(int a,int b){return (a==1&&b==2)||(a==8&&b==4);}
bool same(const Ring&a,const Ring&b){
 if(a.size()!=b.size())return false;size_t j=0;while(j<b.size()&&!(b[j]==a[0]))j++;
 if(j==b.size())return false;
 for(size_t i=1;i<a.size();i++)if(!(a[i]==b[(i+j)%b.size()]))return false;
 return true;
}
vector<Ring> choices(const Ring&r,Policy policy){
 int n=r.size(),start=merge(r.back().w,r[0].w)?1:0;
 Ring shape;vector<int> pos;vector<P> parents;vector<vector<P>> options;
 for(int k=0;k<n;){
   int i=(k+start)%n;Node a=r[i],b=r[(i+1)%n];
   if(merge(a.w,b.w)){
     auto f=faces(a.p,r[(i+2)%n].p);
     if(find(f.begin(),f.end(),b.p)==f.end()||(policy==FIXED&& !(*max_element(f.begin(),f.end(),rankp)==b.p)))return {};
     shape.push_back({a.p,a.w|b.w});k+=2;
   }else if(a.w==3||a.w==12){
     auto f=faces(a.p,b.p);if(f.empty())return {};
     if(policy==FIXED)f={*max_element(f.begin(),f.end(),rankp)};
     f.erase(remove_if(f.begin(),f.end(),[&](P v){return occupied(r,v);}),f.end());if(f.empty())return {};
     shape.push_back({a.p,a.w==3?1:8});pos.push_back(shape.size());parents.push_back(a.p);options.push_back(f);
     shape.push_back({{},a.w==3?2:4});++k;
   }else{shape.push_back(a);++k;}
 }
 if(shape.size()<3)return {};
 if(pos.empty())return {shape};
 vector<Ring> out;
 auto recurse=[&](auto&&self,int j)->void{
   if(j==(int)pos.size()){out.push_back(shape);return;}
   for(P p:options[j]){
     bool used=false;for(int i=0;i<j;i++)if(shape[pos[i]].p==p){used=true;break;}
     if(!used){shape[pos[j]].p=p;self(self,j+1);}
   }
 };
 recurse(recurse,0);
 if(out.size()<2||policy==ALL||policy==FIXED)return out;
 vector<int> order(pos.size());for(int i=0;i<(int)pos.size();i++)order[i]=i;
 sort(order.begin(),order.end(),[&](int i,int j){return lexp(parents[i],parents[j]);});
 // Lexicographically best by (height,site) can never be dominated in all heights
 // if chosen among the Pareto frontier (coordinate ties are handled after filtering).
 vector<Ring> front;
 for(auto &a:out){
   bool dominated=false;
   for(auto& b:out){bool all=true,strict=false;for(int j:pos){int d=ht(b[j].p)-ht(a[j].p);if(d<0){all=false;break;}if(d>0)strict=true;}
     if(all&&strict){dominated=true;break;}}
   if(!dominated)front.push_back(a);
 }
 if(policy==HEIGHT||front.empty())return front;
 auto lt=[&](const Ring&a,const Ring&b){for(int j:order){auto p=a[pos[j]].p,q=b[pos[j]].p;if(!(p==q))return rankp(p,q);}return false;};
 return {*max_element(front.begin(),front.end(),lt)};
}
Ring Q(const Ring&r,int phase,bool inv=false){
 Ring result(r.size());for(size_t i=0;i<r.size();i++){
   auto j=(i+1)%r.size();result[i]={r[(i+phase)%r.size()].p,inv?((r[i].w&5)|(r[j].w&10)):((r[i].w&10)|(r[j].w&5))};
 } return result;
}
int indegree(const Ring&mid,Policy pol){
 auto candidates=choices(mid,ALL);int count=0;
 for(auto &r:candidates){auto back=choices(r,pol);if(any_of(back.begin(),back.end(),[&](auto &v){return same(mid,v);}))++count;}
 return count;
}
struct Row{long long alive=0,dead=0,dead_branch=0,alive_branch=0,prior_branch_die=0,prior_branch_survive=0,zeros=0,deadzeros=0;
 long double sum=0,sumdead=0,all_sum=0,all_dead=0,choice_bits=0;long long all_zero=0,all_zero_dead=0;int maxlen=0;};
int main(int argc,char**argv){
 if(argc!=4)return 1;string mode=argv[1];unsigned seed=stoul(argv[2]);int horizon=stoi(argv[3]);
 bool bounce=mode=="bounce",fixed=bounce||mode=="fixed",random=mode=="random";
 Policy pol=fixed?FIXED:(random?HEIGHT:FREE);mt19937_64 rng(seed);
 vector<Row> rows(horizon+1);vector<int> table;
 ifstream known("degrees.tsv");int h,fo,fi,ho,hi,xo,xi,ai,ao;
 string stem=mode+"_"+to_string(seed);
 ofstream outcomes(stem+"_starts.csv");outcomes<<"word,initial_height_out,first_failed_step,length_at_end\n";
 for(int id=0;id<65536;id++){
   if(!(known>>h>>fo>>fi>>ho>>hi>>xo>>xi>>ai>>ao)||h!=id)throw runtime_error("degree rows");
   Ring r={{{0,0,0},id>>12},{{1,1,0},(id>>8)&15},{{1,0,1},(id>>4)&15},{{0,1,1},id&15}};
   int phase=0,direction=1,P=bounce?1:(fixed?xi:(random?hi:fi)),death=0,prevdegree=-1,allP=ai;
   if(mode=="free" && (int(choices(r,HEIGHT).size())!=ho||indegree(Q(r,0,true),FREE)!=fi))throw runtime_error("initial oracle");
   for(int t=0;t<=horizon;t++){
     auto&row=rows[t];row.maxlen=max(row.maxlen,(int)r.size());
     auto mid=t==horizon?vector<Ring>{}:(direction==1?choices(r,pol):choices(Q(r,phase,true),FIXED));
     if(t<horizon&&mid.empty()&&!bounce){
       if(allP)row.all_dead+=log2(allP);else ++row.all_zero_dead;
       ++row.dead;row.dead_branch+=ho>1;row.prior_branch_die+=prevdegree>1;if(P)row.sumdead+=log2(P);else ++row.deadzeros;
       death=t+1;break;
     }
     if(allP)row.all_sum+=log2(allP);else ++row.all_zero;
     if(random&&!mid.empty())row.choice_bits+=log2(mid.size());
     ++row.alive;row.alive_branch+=ho>1;row.prior_branch_survive+=prevdegree>1;if(P)row.sum+=log2(P);else ++row.zeros;
     if(t==horizon)break;
     if(mid.empty()){direction=-direction;continue;}
     if(!fixed)prevdegree=random?mid.size():choices(r,HEIGHT).size();
     const int pick=random&&mid.size()>1?uniform_int_distribution<int>(0,mid.size()-1)(rng):0;
     if(!fixed)P=indegree(mid[pick],pol);else P=1;
     if(!P)throw runtime_error("incoming predecessor absent");
     if(direction==1)allP=choices(mid[pick],ALL).size();
     r=direction==1?Q(mid[pick],phase):mid[pick];phase=1-phase;
     if(direction==-1)allP=choices(Q(r,phase,true),ALL).size();
   }
   outcomes<<id<<','<<ho<<','<<death<<','<<r.size()<<'\n';
 }
 ofstream f(stem+"_times.csv");f<<setprecision(14)<<"t,present,can_advance,dead_on_next,branch_initial_survive,branch_initial_die,P0_survive,P0_die,mean_logP_present,mean_logP_survive,mean_logP_die,max_length,preceding_branch_die,preceding_branch_survive,all_P0_survive,all_P0_die,all_logP_present,all_logP_survive,all_logP_die,choice_bits_per_success\n";
 for(int t=0;t<=horizon;t++){auto &r=rows[t];auto avg=[](long double x,long long n){return n?double(x/n):nan("");};
 f<<t<<','<<r.alive+r.dead<<','<<r.alive<<','<<r.dead<<','<<r.alive_branch<<','<<r.dead_branch<<','<<r.zeros<<','<<r.deadzeros<<','<<avg(r.sum+r.sumdead,r.alive+r.dead-r.zeros-r.deadzeros)<<','<<avg(r.sum,r.alive-r.zeros)<<','<<avg(r.sumdead,r.dead-r.deadzeros)<<','<<r.maxlen<<','<<r.prior_branch_die<<','<<r.prior_branch_survive<<','<<r.all_zero<<','<<r.all_zero_dead<<','<<avg(r.all_sum+r.all_dead,r.alive+r.dead-r.all_zero-r.all_zero_dead)<<','<<avg(r.all_sum,r.alive-r.all_zero)<<','<<avg(r.all_dead,r.dead-r.all_zero_dead)<<','<<avg(r.choice_bits,t==horizon?0:r.alive)<<'\n';}
 return 0;
}
