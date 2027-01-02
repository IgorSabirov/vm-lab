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
    if(d<=cutoff)continue;
    for(const auto&A:l.terms[i])for(const auto&B:r.terms[j]){
      int z[MAX],m=k-A.skip-B.skip,span=m+A.k+B.k;assert(m>=0&&span+(A.mask!=0)+(B.mask!=0)==d);
      memcpy(z,A.raw,A.k*sizeof(int));
      memcpy(z+A.k,raw+A.skip,m*sizeof(int));
      memcpy(z+A.k+m,B.raw,B.k*sizeof(int));
      for(int N=cutoff;N<d;N++){
        int count=0;
        if(N<=span){
          if(!valid(A.mask,z[N-1])||!valid(B.mask,z[span%N]))continue;
          if(memcmp(z,z+N,(span-N)*sizeof(int)))continue;
          count=1;
        }else{
          assert(N==span+1&&A.mask&&B.mask);
          for(int u=0;u<256;++u)count+=valid(A.mask,u)&&valid(B.mask,u);
        }
        periodic[branch][N]+=weight*A.w*B.w*count;
      }
    }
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
