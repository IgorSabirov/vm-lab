// Dynamic ring in coordinates opposite to the advance of A relative to B.
// Measure immediately before I in both directions. Rotate after cuts freely.
#include <bits/stdc++.h>
using namespace std;
constexpr int maxlev=20;
int top;
struct Result { int J[maxlev+1],T[maxlev+1],H[maxlev+1],I[maxlev+1],L[maxlev+1],sp[maxlev+1],mg[maxlev+1],period=0; };
string name="GS";
int wrap(int i,int n){return i<0?i+n:i>=n?i-n:i;}
constexpr int cap=20;
bool leader(const string&z){
 for(size_t j=1;j<z.size();j++)if(z.substr(j)+z.substr(0,j)<z)return false;
 return true;
}
vector<string> inputs(){
 vector<string>w;
 for(int n=1;n<=9;n++)for(int u=0;u<(1<<(2*n));u++){
   string z;int comb=0;
   for(int j=0;j<n;j++){int m=(u>>(2*j))&3;z+=char(48+m);comb|=m;}
   if(comb==3&&(z+z).find("12")==string::npos&&leader(z))w.push_back(z);
 }
 sort(w.begin(),w.end());assert(w.size()==22201);return w;
}
template<int sign,bool G>
struct Ring {
 int n,p,m;
 int x[cap],c[cap]; // A, B, colours 1,2,3
 int sp=0,mg=0,rawT=0,hold=0,inward=0;
 int out=sign==1?1:2;
 void colors(){
    int hit=0;
    if(G)for(int i=0;i<p;i++)for(int j=p;j<m;j++)if(x[i]==x[j])hit|=(1<<i)|(1<<j);
    for(int i=0;i<m;i++)c[i]=hit&(1<<i)?1+(c[i]+(sign<0))%3:c[i]==3?3:3-c[i];
 }
 void move(int d=1){for(int i=0;i<p;i++)x[i]=wrap(x[i]-d,n);}
 Ring(const string&z):n(z.size()),p(0),m(0){
    for(int r=0;r<2;r++){
     for(int i=0;i<n;i++)if((z[i]-'0')&(1<<r)){x[m]=wrap(sign*i,n);c[m++]=1;}
     if(!r)p=m;
    }
    assert(m<=18&&p>0&&p<m);
    if(sign<0){colors();move();}
 }
 bool same(const Ring&v)const{
    if(n!=v.n)return false;
    int a[9]={},b[9]={};
    for(int i=0;i<m;i++){a[x[i]]+=c[i]<<(i<p?0:2);b[v.x[i]]+=v.c[i]<<(i<p?0:2);}
    for(int r=0;r<n;r++){
     bool ok=true;for(int j=0;j<n;j++)if(a[j]!=b[wrap(j+r,n)]){ok=false;break;}
     if(ok)return true;
    }
    return false;
 }
 int step(int limit){
    int hit=0,d=n;bool touch=false;
    struct Act{int l,r,d;};Act edits[81];int count=0,first=0;
    for(int i=0;i<p;i++)for(int j=p;j<m;j++){
      const int dx=wrap(x[i]-x[j],n);
      if(dx==0){hit|=(1<<i)|(1<<j);rawT++;hold+=c[i]==c[j]&&c[i]==3-out;}
      d=min(d,dx);
      if(dx==n-1)touch=true;
      if(c[i]!=c[j]||c[i]==3)continue;
      bool ab=c[i]==out;
      if(dx==0||dx==(ab?n-1:1)){
       int l=ab?i:j, r=ab?j:i;
       if(!dx)edits[count++]={l,r,1};
       else { // occupied neighbours may cancel the candidate below
        assert(count<81);
        edits[count++]={l,r,-1};
       }
      }
    }
    if(!touch&&d>=2&&limit>=2){
       int skip=min(limit,d-1);move(skip);
       if(skip&1)for(int i=0;i<m;i++)if(c[i]!=3)c[i]=3-c[i];
       return skip;
    }
    if(count){
       for(int i=0;i<count;i++)if(edits[i].d<0){
        auto [l,r,v]=edits[i];
        if(hit&((1<<l)|(1<<r)))edits[i].d=0;
        else if(x[r]==0)first=1;
       }
       int old[cap];
       for(int i=0;i<m;i++)old[i]=x[i]=wrap(x[i]+first,n);
       for(int i=0;i<count;i++){
        auto [l,r,k]=edits[i];if(!k)continue;
        for(int j=0;j<m;j++)if(old[j]>old[l])x[j]+=k;
        n+=k;
        if(k>0){x[r]++;sp++;}else {mg++;inward+=l>=p;}
       }
    }
    if(sign>0){move();colors();}else{colors();move();}
    return 1;
 }
 void run(Result&r){
    Ring initial=*this;int t=0;
    for(int i=6;i<=top;i++){
      while(t<(1<<i)){
       t+=step(n==initial.n&&!r.period?1:(1<<i)-t);
       if(!r.period&&same(initial))r.period=t;
      }
      r.J[i]=rawT-hold+inward;r.T[i]=rawT;r.H[i]=hold;r.I[i]=inward;r.L[i]=n;r.sp[i]=sp;r.mg[i]=mg;
      assert(n==initial.n+sp-mg);
    }
 }
};
int main(int argc,char**argv){
 assert(argc==4);top=atoi(argv[1]);assert(top>=8&&top<=maxlev);
 auto words=inputs();int N=words.size();string laws=argv[2];assert(laws=="G");ofstream out(argv[3]);
 out<<"word,law,sign,period";for(int i=6;i<=top;i++)out<<",L"<<(1<<i)<<",split"<<(1<<i)<<",merge"<<(1<<i)<<",T"<<(1<<i)<<",hold"<<(1<<i)<<",incoming"<<(1<<i)<<",J"<<(1<<i);out<<'\n';
 for(char law:laws)for(int sign:{1,-1}){
   vector<Result> z(N);
   #pragma omp parallel for schedule(dynamic,16)
   for(int j=0;j<N;j++){
     auto &w=words[j];
     if(law=='G'&&sign==1)Ring<1,true>(w).run(z[j]);
     if(law=='G'&&sign==-1)Ring<-1,true>(w).run(z[j]);
     if(law=='S'&&sign==1)Ring<1,false>(w).run(z[j]);
     if(law=='S'&&sign==-1)Ring<-1,false>(w).run(z[j]);
   }
   long long sums[maxlev+1]={};int pr=0;
   for(int j=0;j<N;j++){
    auto&r=z[j];out<<words[j]<<','<<law<<','<<sign<<','<<r.period;pr+=r.period>0;
    for(int i=6;i<=top;i++){sums[i]+=r.L[i];out<<','<<r.L[i]<<','<<r.sp[i]<<','<<r.mg[i]<<','<<r.T[i]<<','<<r.H[i]<<','<<r.I[i]<<','<<r.J[i];}out<<'\n';
   }
   out.flush();cerr<<law<<sign<<" period="<<pr<<" L=";
   for(int i=6;i<=top;i++)cerr<<(double)sums[i]/N<<" ";cerr<<endl;
 }
}
