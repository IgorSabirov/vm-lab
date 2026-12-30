// Audit of the full 8-site search. No imports from the necklace implementation.
// Only quotient A by a rotation. All 65536 choices of B are represented per A.
// Use the equality partitions merely as a cache for the very first profile.
#include<bits/stdc++.h>
#include<omp.h>
using namespace std;
using W=string;
struct Ring{
 W x,y;
 Ring step(int sign)const;
 W norm()const{
    W ans;
    for(int s:{-1,1})for(int j=0;j<8;j++){
        W v;for(int k=0;k<8;k++){
           int i=(j+8+k*s)%8;
           int a=s==1?x[i]:y[i],b=s==1?y[i]:x[i];
           v+="0123456789ABCDEF"[(a&1)+2*(a&2)+2*(b&1)+4*(b&2)];
        }
        if(ans.empty()||ans>v)ans=v;
    }
    return ans;
 }
};
void layer(Ring&r,int s){
   for(int i=0;i<int(r.x.size());i++){
     int a=r.x[i],b=r.y[i];
     auto g=[&](int c){
        int p=c&1,x=c>>1,h=(a&&b);
        return s>0?x+2*(p^(h*x)):(x^(h*p))+2*p;
     };
     r.x[i]=g(a);r.y[i]=g(b);
   }
}
Ring Ring::step(int sign)const{
 Ring u=*this,z;
 if(sign<0){layer(u,sign);rotate(u.x.begin(),u.x.end()-1,u.x.end());}
 int n=x.size();
 auto merge=[&](int i){
   int j=(i+1)%n;
   if(u.x[i]==1&&!u.y[i]&&u.y[j]==1&&!u.x[j])return 1;
   if(u.y[i]==2&&!u.x[i]&&u.x[j]==2&&!u.y[j])return 2;
   return 0;
 };
 auto out=[&](int a,int b){z.x+=char(a);z.y+=char(b);};
 for(int i=0;i<n;i++){
    if(merge((i+n-1)%n))continue;
    int a=u.x[i],b=u.y[i],q=merge(i);
    if(q)out(q,q);
    else if(a==b&&a==1){out(1,0);out(0,1);}
    else if(a==b&&a==2){out(0,2);out(2,0);}
    else out(a,b);
 }
 if(sign>0){rotate(z.x.begin(),z.x.begin()+1,z.x.end());layer(z,sign);}
 return z;
}
const int p[]={2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109,113,127};
int16_t F[128][31];
W signature(const Ring&v,int prev){
 const int n=v.x.size();assert(n<128);
 int k=upper_bound(begin(p),end(p),n)-p;W key((char*)&prev,sizeof(prev));key+=char(n);
 if(n==0)abort();
 short left[4]={},right[4]={};
 for(int i=0;i<n;i++){left[(int)v.x[i]]++;right[(int)v.y[i]]++;}
 int16_t marg[31]={};
 for(int i=0;i<k;i++)for(int a=0;a<4;a++)marg[i]-=F[left[a]][i]+F[right[a]][i];
 for(int d=0;d<n;d++){
   int c[16]={};
   for(int i=0;i<n;i++)c[4*v.x[(i+d)%n]+v.y[i]]++;
   int16_t r[31];memcpy(r,marg,2*k);
   for(int a:c)if(a>1)for(int j=0;j<k&&p[j]<=a;j++)r[j]+=F[a][j];
   key.append((char*)r,2*k);
 }
 return key;
}
struct Branch{
 int sign,h;
 vector<unordered_map<W,int>> seen;
 vector<W> labels;
 Branch(int s,int n):sign(s),h(n),seen(n){}
 void train(Ring v){
   int j=0;auto name=v.norm();
   for(int t=0;t<h;t++){
      if(t)v=v.step(sign);
      auto &q=seen[t];j=q.emplace(signature(v,j),q.size()).first->second;
   }
   if((int)labels.size()==j)labels.push_back(name);else assert(labels[j]==name);
 }
 int match(Ring v,int j)const{
   for(int t=1;t<h;t++){
      v=v.step(sign);auto &q=seen[t];auto k=q.find(signature(v,j));if(k==q.end())return -1;j=k->second;
   }
   return j;
 }
};
int main(int argc,char**argv){
 assert(argc==2);
 for(int c=2;c<128;c++)for(int j=0;j<31;j++)for(int a=c;a%p[j]==0;a/=p[j])F[c][j]+=c;
 W port[65536];vector<int> sector,leaders;int id[65536],mult[65536];bool tar[65536];
 map<W,int> un;vector<W> shape;
 for(int i=0;i<65536;i++){
   int m[4]={-1,-1,-1,-1},k=0;W y;
   for(int j=0;j<8;j++){int a=(i>>(2*j))&3;port[i]+=char(a);if(m[a]==-1)m[a]=k++;y+=char(m[a]);}
   auto [it,ok]=un.emplace(y,un.size());if(ok)shape.push_back(y);id[i]=it->second;
   tar[i]=__builtin_popcount(i&0x5555)==2&&__builtin_popcount(i&0xaaaa)==2;
   if(tar[i])sector.push_back(i);
   int lo=i,freq=0;
   for(int j=0;j<16;j+=2){int x=((i>>j)|(unsigned(i)<<(16-j)))&65535;lo=min(lo,x);freq+=(x==i);}
   if(i==lo){leaders.push_back(i);mult[i]=8/freq;}
 }
 assert(sector.size()==784);Branch plus(1,13),minus(-1,16);
 for(int a:leaders)if(tar[a])for(int b:sector){Ring v{port[a],port[b]};plus.train(v);minus.train(v);}
 assert(plus.labels.size()==38824 && minus.labels.size()==38824);
 int n=shape.size();vector<int> grid(n*n,-1);
 const auto& root=plus.seen[0];
 #pragma omp parallel for schedule(dynamic)
 for(int i=0;i<n;i++)for(int j=0;j<n;j++){
    auto it=root.find(signature({shape[i],shape[j]},0));if(it!=root.end())grid[n*i+j]=it->second;
 }
 set<tuple<int,W,W>> pairs;
 long long total=0,hit=0;
 #pragma omp parallel for schedule(dynamic) reduction(+:total,hit)
 for(int l=0;l<int(leaders.size());l++){
   int a=leaders[l];total+=65536LL*mult[a];
   for(int b=0;b<65536;b++){
     int k=grid[n*id[a]+id[b]];if(k<0)continue;
     hit+=mult[a];if(tar[a]&&tar[b])continue;
     Ring v{port[a],port[b]};
     int i=plus.match(v,k),j=minus.match(v,k);
     if(i!=-1||j!=-1){
        #pragma omp critical
        {
         if(i>=0)pairs.emplace(1,plus.labels[i],v.norm());
         if(j>=0)pairs.emplace(-1,minus.labels[j],v.norm());
        }
     }
   }
 }
 assert(total==4294967296LL && hit==63859536 && pairs.size()==12);
 ifstream f(string(argv[1])+"/special.csv");W s;getline(f,s);set<tuple<int,W,W>> expected;
 while(getline(f,s)){istringstream in(s);W a,b,c;getline(in,a,',');getline(in,b,',');getline(in,c,',');expected.emplace(stoi(a),b,c);}
 assert(expected==pairs);
 cout<<total<<" "<<hit<<" "<<pairs.size()<<" verified, windows 16 and 13"<<endl;
}
