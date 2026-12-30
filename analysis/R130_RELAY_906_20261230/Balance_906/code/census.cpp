#include "word.hpp"
// No target weights in the transition or partition. One representative per
// rotation and reflection combined with exchange of the two ports.
using U=uint64_t;
L f,g;
int H=32;
struct Node{W w;int id,e,z;int base;};
struct Seed{W init;int weight,mass;};
struct R{
 long long words=0,classes=0,left[6]={},t1[6]={},t3[6]={},t6[6]={},t12[6]={},sum[6]={};
 int last[6]={};long double masslog=0;
};
string dest;
int load(const W&w){
 int a=0,b=0;for(int x:w){a+=(x&1)+((x&2)<<3)+((x&4)<<6)+((x&8)<<9);b+=sw(x)&1;b+=((sw(x)&2)<<3)+((sw(x)&4)<<6)+((sw(x)&8)<<9);}
 return min(a,b);
}
string wname(int x){
 W w;for(int i=0;i<4;i++)w+=char((x>>(i*4))&15);return hx(w);
}
// Exponents of 2^(nJ) for all primes up to n. Each lane is signed short.
W profile(const W&w){
 const int n=w.size();assert(n<128);
 Pro z(w);int k=upper_bound(begin(P),end(P),n)-P;
 W key;key.reserve(2*k*n+1);key+=char(n);
 for(int i=0;i<n;i++){
  Val a=z.at(w,i);for(int j=0;j<k;j++){int16_t v=a[j];assert(v==a[j]);key.append((const char*)&v,2);}
 }
 return key;
}
array<int,2> advance(W &w,int s){
 W y=(s>0?w:Q(color(w,g),-1));int a[3]={},m=y.size();
 for(int i=0;i<m;i++){
    int x=y[i],u=y[(i+1)%m];
    if(A(x)&&B(x)&&x!=(s>0?12:3))a[(A(x)>>1)+(B(x)>>1)]++;
    if(s>0 && x==8&&u==4)a[2]++;
    if(s<0 && x==1&&u==2)a[0]++;
 }
 w=interact(y);if(s>0)w=color(Q(w,1),f);
 return {a[0]+a[1]+a[2],a[0]+16*a[1]+256*a[2]};
}
vector<Seed> universe(int n,int K,string select){
 vector<Seed> roots;W z(n+1,0);
 function<void(int,int,int)> rec=[&](int t,int p,int bits){
   if(K>=0&&(bits>K||bits+(n+1-t)*4<K))return;
   if(t>n){
     if(n%p)return;W w=z.substr(1);int l=load(w);
     if(!(l&0xf0f)||!(l&0xf0f0))return;
     if(!select.empty()&&wname(l)!=select)return;
     W u=rotmin(mirror(w));if(u<w)return;
     roots.push_back({w,l,p*(1+(u!=w))});return;
   }
   int start=z[t-p];for(int j=start;j<16;j++){
     z[t]=j;rec(t+1,j==start?p:t,bits+__builtin_popcount(j));
   }
 };
 rec(1,1,0);return roots;
}
int refine(unordered_map<U,int>&idx,int old,int word){return idx.emplace((U(old)<<16)+word,idx.size()).first->second;}
void scan(const vector<Seed>&un,int n,int K,int s,string label){
 const string pre=dest+"/"+label+(s>0?"_future":"_past");
 ofstream report(pre+".csv"),cases(pre+".txt");
 vector<Node> rows;rows.reserve(un.size());map<int,R> stats;
 for(int j=0;j<(int)un.size();j++){const auto &v=un[j];rows.push_back({v.init,0,0,0,j});R&r=stats[v.weight];r.words+=v.mass;r.classes++;r.masslog+=v.mass*log2l(v.mass);}
 for(int d=1;d<=H&&!rows.empty();d++){
    for(auto&[u,a]:stats)fill(begin(a.left),end(a.left),0);
    vector<int> cnt;vector<int> off;
    {unordered_map<W,int> ids;unordered_map<U,int> ec,zc;
    ids.reserve(rows.size());
    for(auto& u:rows){
       if(d>1){auto b=advance(u.w,s);u.e=refine(ec,u.e,b[0]);u.z=refine(zc,u.z,b[1]);}
       W str=profile(u.w);str.append((const char*)&u.id,4);
       auto [it,ins]=ids.try_emplace(move(str),ids.size());
       u.id=it->second;if(ins)cnt.push_back(0);
       cnt[u.id]++;
    }}
    int tot=0;off.reserve(cnt.size()+1);for(int j:cnt){off.push_back(tot);if(j>1)tot+=j;}off.push_back(tot);
    vector<Node> left(tot);
    for(auto&u:rows){int id=u.id;if(off[id+1]>off[id])left[off[id]+(--cnt[id])]=move(u);}
    rows.swap(left);left.clear();left.shrink_to_fit();
    for(auto&u:rows)assert(!u.w.empty());
    for(int b=0;b+1<(int)off.size();b++){
       int i=off[b],j=off[b+1];if(i==j)continue;
       // count multiplicity in each common profile history
       unordered_map<U,int> hist;
       auto keys=[&](const Node&u){
         U k=un[u.base].weight;
         return array<U,6>{k,(1ull<<60)+(U(u.e)<<16)+k,(2ull<<60)+(U(u.z)<<16)+k,3ull<<60,(4ull<<60)+u.e,(5ull<<60)+u.z};
       };
       for(int t=i;t<j;t++)for(U k:keys(rows[t]))hist[k]++;
       for(int t=i;t<j;t++){
          auto&v=un[rows[t].base];auto&r=stats.at(v.weight);auto a=keys(rows[t]);
          for(int h=0;h<6;h++)if(hist.at(a[h])>1){r.left[h]+=v.mass;r.last[h]=d;r.sum[h]+=v.mass;}
       }
       if(d==H){
          for(int t=i;t<j;t++){const Seed &u=un[rows[t].base];cases<<b<<","<<wname(u.weight)<<","<<hx(u.init)<<","<<rows[t].e<<","<<rows[t].z<<"\n";}
       }
    }
    if(d==1||d==3||d==6||d==12)for(auto&[u,a]:stats)copy(begin(a.left),end(a.left),d==1?a.t1:d==3?a.t3:d==6?a.t6:a.t12);
 }
 report<<"N,pool,orientation,load,words,classes,Hmask";
 for(auto k:{"O","OM","OZ","blindO","blindOM","blindOZ"})for(auto col:{"depth","left","avg","u1","u3","u6","u12"})report<<","<<k<<"_"<<col;
 report<<"\n";
 for(auto &[l,r]:stats){
    report<<n<<","<<K<<","<<s<<","<<wname(l)<<","<<r.words<<","<<r.classes<<","<<setprecision(13)<<double(log2l(r.words)-r.masslog/r.words);
    for(int h=0;h<6;h++)assert(r.left[h]<=r.words&&r.sum[h]<=r.words*H);for(int h=0;h<6;h++)report<<","<<(r.last[h]==H?0:1+r.last[h])<<","<<r.left[h]<<","<<1.+double(r.sum[h])/r.words<<","<<r.t1[h]<<","<<r.t3[h]<<","<<r.t6[h]<<","<<r.t12[h];
    report<<"\n";
 }
 cerr<<pre<<" "<<un.size()<<" "<<stats.size()<<" left "<<rows.size()<<"\n";
}
int main(int argc,char**argv){
 assert(argc==5&&sizeof(int)==4);init();ifstream in("inputs/fit.txt");W st;in>>st;f=rule(st);g=inv(f);assert(sym(f));
 dest=argv[1];int n=stoi(argv[2]),K=stoi(argv[3]);string lab=argv[4];
 auto u=universe(n,K,"");
 for(int s:{1,-1})scan(u,n,K,s,lab);return 0;
}
