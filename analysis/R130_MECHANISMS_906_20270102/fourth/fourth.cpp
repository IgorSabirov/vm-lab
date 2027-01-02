#include <string>
#include <array>
#include <vector>
#include <cstring>
#include <iostream>
#include <cassert>
#include <unordered_map>
#include <cstdint>
#include <cstdlib>
using namespace std;
using ll=long long;
constexpr int MAX=32;
int s,stationary,motion; bool contact;
int leftpair(int r){return (r==2)?1:((r==4)?8:0);}
int rightpair(int l){return (l==1)?2:((l==8)?4:0);}
bool pairOK(int l,int r){return (l==1&&r==2)||(l==8&&r==4);}
int invword(const int*x,int n,int*out){
 int m=0;
 for(int i=0;i<n;++i){
  if(i+1<n&&pairOK(x[i],x[i+1])){out[m++]=x[i]|x[i+1];i++;}
  else if(x[i]==3){out[m++]=1;out[m++]=2;}
  else if(x[i]==12){out[m++]=8;out[m++]=4;}
  else out[m++]=x[i];
 }
 return m;
}
int pre[256][2][2],post[256];
int gate(int x){return (x&48)==48;}
void setup(){
 int D[16]={0,9,1,3,4,13,2,7,8,6,5,11,12,14,10,15},Di[16];
 for(int i=0;i<16;++i)Di[D[i]]=i;
 stationary=s==1?170:85; motion=stationary^255;
 for(int v=0;v<256;++v) {
   int x=v&15;
   int sw=(x>>2)|((x&3)<<2);
   bool hit=contact&&(x&5)&&(x&10);
   int pos=sw^(hit?x&12:0), neg=sw^(hit?x&3:0);
   post[v]=(v&240)|(s==1?x:pos);
   for(int a=0;a<2;a++)for(int b=0;b<2;b++){
     int diff=s*(b-a),u=v>>4;
     pre[v][a][b]=((diff==0?u:(diff==1?D[u]:Di[u]))<<4)|(s==1?neg:x);
     assert(gate(pre[v][a][b])==gate(v));
   }
 }
}
bool valid(int mask,int x){
 if(mask==0)return true;
 if(mask<16)return mask!=x;
 return int(bool(x&(mask&48)))==(mask&1);
}
int cardinal(int m){return !m?256:((m<16)?255:128);}
struct Variant{
 int raw[4],k,skip,mask,w;
};
struct Side{
 ll sum[5]={};
 vector<Variant> terms[5];
 void append(const int*raw,int k,int skip,int mask,int w){
   int d=k-skip+(mask!=0);
   assert(d>=0&&d<=4&&k<=4);
   Variant a{};
   memcpy(a.raw,raw,k*sizeof(int));
   a.k=k;a.skip=skip;a.mask=mask;a.w=w;
   terms[d].push_back(a);
   sum[d]+=w*(mask?cardinal(mask):1);
 }
};
unordered_map<unsigned int,Side> cached;
const Side& side(bool right,int extra,int g,int g0,int fixed,int adj){
 int mask=right?motion:stationary,freepart=mask^255;
 if(!(right?rightpair(adj):leftpair(adj)))adj=0;
 unsigned key=(int(right)<<25)|(extra<<18)|(g<<17)|(g0<<16)|(fixed<<8)|adj;
 auto it=cached.find(key);if(it!=cached.end())return it->second;
 auto&res=cached[key];
 auto emit=[&](int vi,int vo,int ext,int w){
   // Inner partial cell vi. Optional neighbor, already pulled back past D and pre-color, is vo.
   for(int e=0;e<256;e++)if(!(e&mask)){
      int m=0;
      if(e&48)m=(mask&48)|ext;
      else if(ext)continue;
      int x[2],raw[6],n=vo<0?1:2;
      if(vo<0)x[0]=post[vi|e];
      else{
       x[right?0:1]=post[vi|(vo&freepart)];
       x[right?1:0]=post[(vo&mask)|e];
      }
      int k=invword(x,n,raw);
      int skip=right?pairOK(adj,x[0]):pairOK(x[n-1],adj);
      if(skip){assert(raw[right?0:k-1]==x[right?0:n-1]);raw[right?0:k-1]|=adj;}
      int forbid=right?rightpair(x[n-1]):leftpair(x[0]);
      if(forbid){
        assert(m==0&&!skip||m==0&&n>=2);
        res.append(raw,k,skip,forbid,w);
        raw[right?k-1:0]|=forbid;
      }
      res.append(raw,k,skip,m,w);
   }
 };
 if(extra<16)emit(fixed,-1,g,1);
 if(extra!=0){
    for(int u=0;u<256;++u)if(gate(u)==g&&((extra<16&&u==extra)||(extra>=16&&valid(extra,u)))){
       for(int ext=0;ext<2;++ext){
        int v=right?pre[u][g0][ext]:pre[u][ext][g0];
        emit(fixed,v,ext,extra<16?-1:1);
       }
    }
 }
 return res;
}
struct Pattern{
  int b[4]; // from innermost to outermost, negative outer entry denotes mask
  int w;
};
struct Group{
  int d=0,skip=0;
  vector<Pattern> pat;
  unordered_map<uint32_t,int> fixed;
  unordered_map<uint32_t,vector<pair<int,int>>> masks;
  vector<int> filter[256];
  int query(const int*u) const{
    if(!d)return fixed.at(0);
    uint32_t key=0;
    for(int e=0;e<d-1;e++)key=key*256+u[e];
    auto fi=fixed.find(key*256+u[d-1]);
    int sum=fi!=fixed.end()?fi->second:0;
    if(!masks.empty()){
      auto mi=masks.find(key);
      if(mi!=masks.end())for(auto [m,w]:mi->second)if(valid(m,u[d-1]))sum+=w;
    }
    return sum;
  }
  void init(){
    for(int t=0;t<(int)pat.size();t++){
      auto&v=pat[t];auto a=v.b;
      uint32_t k=0;
      for(int e=0;e<d-1;e++)k=k*256+a[e];
      if(d==0||a[d-1]>=0){
        fixed[d==0?0:k*256+a[d-1]]+=v.w;
        if(d>0)filter[a[d-1]].push_back(t);
      }
      else{
        masks[k].emplace_back(-a[d-1],v.w);
        for(int u=0;u<256;u++)if(valid(-a[d-1],u))filter[u].push_back(t);
      }
    }
  }
};
unordered_map<const Side*,vector<Group>> groups;
const vector<Group>&getGroups(const Side&side,bool right){
 auto it=groups.find(&side);if(it!=groups.end())return it->second;
 auto&res=groups[&side];res.reserve(10);
 for(int i=0;i<5;i++)for(int sk=0;sk<2;sk++){
    Group g{};g.d=i;g.skip=sk;
    for(auto&a:side.terms[i])if(a.skip==sk){
      Pattern pt{};pt.w=a.w;
      int t=0;
      for(int k=sk;k<a.k;k++)pt.b[t++]=a.raw[right?k:a.k-1-k];
      if(a.mask)pt.b[t++]=-a.mask;
      assert(t==i);
      g.pat.push_back(pt);
    }
    if(!g.pat.empty()){g.init();res.emplace_back(std::move(g));}
 }
 return res;
}
bool ok(int mark,int letter){return mark>=0?mark==letter:valid(-mark,letter);}
int bothknown(int a,int b){
  if(a>=0)return ok(b,a);
  if(b>=0)return ok(a,b);
  int c=0;
  for(int j=0;j<256;j++)c+=ok(a,j)&&ok(b,j);
  return c;
}
struct Key{
 const Group *A,*B;
 bool operator==(const Key&b)const{return A==b.A&&B==b.B;}
};
struct Hasher{
 size_t operator()(const Key&k)const{return size_t(k.A)*1000000007+size_t(k.B);}
};
unordered_map<Key,ll,Hasher> hcache[5];
ll fullMatch(const Group&A,const Group&B,int h){
 auto &ca=hcache[h]; Key key{&A,&B};
 auto it=ca.find(key);if(it!=ca.end())return it->second;
 ll v=0;
 if(h==1){
   int aa[256]={},bb[256]={};
   for(int q=0;q<256;q++){
     for(int t:A.filter[q])aa[q]+=A.pat[t].w;
     for(int t:B.filter[q])bb[q]+=B.pat[t].w;
     v+=aa[q]*bb[q];
   }
 }else{
   for(auto&a:A.pat){
     auto r=a.b+A.d-h;
     for(auto t:B.filter[r[0]]){
       auto&b=B.pat[t];
       auto q=b.b+B.d-h;
       if(!ok(r[h-1],q[0]))continue;
       if(h>=3&&r[1]!=q[h-2])continue;
       if(h==4&&r[2]!=q[1])continue;
       v+=a.w*b.w;
     }
   }
 }
 ca.emplace(key,v);return v;
}
ll general(const Group&A,const Group&B,int k,const int*raw,int N){
  int i=A.d,j=B.d,g=N-k;
  int c[MAX];
  if(g>=max(i,j))return fullMatch(A,B,i+j-g);
  memcpy(c,raw,k*sizeof(int));
  if(A.skip)c[0]|=leftpair(c[0]);
  if(B.skip)c[k-1]|=rightpair(c[k-1]);
  if(g<=0){
    for(int a=N;a<k;a++)if(c[a]!=c[a-N])return 0;
    int x[4],y[4];
    for(int a=0;a<i;a++)x[a]=c[N-1-a%N];
    for(int a=0;a<j;a++)y[a]=c[(k+a)%N];
    return ll(A.query(x))*B.query(y);
  }
  bool rev=(j>i);
  auto&l=rev?B:A;auto&r=rev?A:B;
  if(rev){for(int t=0;t<k/2;t++)swap(c[t],c[k-1-t]);swap(i,j);}
  int outer=i%N;int ci=(N-outer)%N;
  if(ci>=k)ci=k-1;
  bool usefilter=((N-i%N)%N)<k;
  long long total=0;
  auto visit=[&](auto&pat){
    for(int t=0;t<g;t++)c[N-1-t]=pat.b[t];
    for(int t=g;t<i;t++)if(!ok(pat.b[t],c[N-1-t%N]))return;
    int y[4];
    for(int t=0;t<j;t++)y[t]=c[(k+t)%N];
    total+=ll(pat.w)*r.query(y);
  };
  if(usefilter){for(int t:l.filter[c[ci]])visit(l.pat[t]);}
  else for(auto&pat:l.pat)visit(pat);
  return total;
}
ll sums[4][MAX]={},loadv[MAX]={},periodic[4][MAX]={};
int cutoff=99;
void word(int branch,int weight,int cl,int cr,int n,const int*y){
 assert(n>=2);
 for(int gl=0;gl<2;gl++)for(int gr=0;gr<2;gr++){
  int v[MAX],x[MAX],raw[MAX];
  for(int j=0;j<n;j++)
    v[j]=pre[y[j]][j==0?gl:gate(y[j-1])][j+1==n?gr:gate(y[j+1])];
  for(int j=0;j<n-1;j++)x[j]=post[(v[j]&motion)|(v[j+1]&stationary)];
  int k=invword(x,n-1,raw);
  auto &l=side(false,cl,gl,gate(y[0]),v[0]&stationary,x[0]);
  auto &r=side(true,cr,gr,gate(y[n-1]),v[n-1]&motion,x[n-2]);
  for(int i=0;i<5;i++)if(!l.terms[i].empty())for(int j=0;j<5;j++)if(!r.terms[j].empty()){
    int d=k+i+j;assert(d<MAX);
    loadv[d]+=ll(l.terms[i].size())*r.terms[j].size();
    sums[branch][d]+=weight*l.sum[i]*r.sum[j];
  }
  auto &gL=getGroups(l,false),&gR=getGroups(r,true);
  for(auto&A:gL)for(auto&B:gR){
      int d=k+A.d+B.d;
      for(int N=cutoff;N<d;N++)periodic[branch][N]+=weight*general(A,B,k,raw,N);
  }
 }
}
int main(int argc,char**argv){
 assert(argc>=3);
 s=atoi(argv[2]);contact=argv[1][0]=='G';
 if(argc>=4)cutoff=atoi(argv[3]);
 setup();int branch,weight,l,r; char h[128];
 while(scanf("%d%d%d%d%120s",&branch,&weight,&l,&r,h)==5){
   int y[MAX];int n=strlen(h)/2;
   assert(n>0&&n<=11);
   for(int i=0;i<n;i++){ char a[]={h[2*i],h[2*i+1],0};y[i]=strtol(a,nullptr,16);}
   word(branch,weight,l,r,n,y);
 }
 for(int d=0;d<MAX;d++)if(loadv[d]||d>=cutoff){
   cout<<d<<' '<<loadv[d];
   for(int b=0;b<4;b++)cout<<' '<<sums[b][d];
   for(int b=0;b<4;b++)cout<<' '<<periodic[b][d];
   cout<<'\n';
 }
}
