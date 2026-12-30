// Independent tagged G on 3 positions of each species. Sorted supports with a marked A at 0.
#include <bits/stdc++.h>
using namespace std;
struct State{
  // port 0=absent, else 4*tag+colour
  struct V{int a,b; bool operator==(const V&z)const{return a==z.a&&b==z.b;}};
  int n=0;V x[220];
  static int c(int a){return a&3;}
  static char hex(V v){int a=c(v.a),b=c(v.b);return "0123456789ABCDEF"[(a&1)+2*(a&2)+2*(b&1)+4*(b&2)];}
  string word() const{string w;for(int i=0;i<n;i++)w+=hex(x[i]);return w;}
  bool same(const State&z)const{
    if(n!=z.n)return false;
    for(int i=0;i<n;i++)if(x[i].a==z.x[0].a){
        for(int j=0;j<n;j++)if(!(x[(i+j)%n]==z.x[j]))return false;
        return true;
    }return false;
  }
  static int nxt(int a,bool meet,int s){
    if(!a)return 0;
    int q=c(a);return a-q+(meet?1+(q+(s<0))%3:(q==3?3:3-q));
  }
  void mix(int s){
    int t=x[s<0?n-1:0].a;
    if(s<0)for(int i=n-1;i>=0;i--)x[i].a=i?x[i-1].a:t;
    else for(int i=0;i<n;i++)x[i].a=i+1<n?x[i+1].a:t;
  }
  void local(int s){for(int i=0;i<n;i++){V&t=x[i];bool h=t.a&&t.b;t={nxt(t.a,h,s),nxt(t.b,h,s)};}}
  static int link(V u,V v){
    if(c(u.a)==1&&!u.b&&!v.a&&c(v.b)==1)return 1;
    if(!u.a&&c(u.b)==2&&c(v.a)==2&&!v.b)return 2;
    return 0;
  }
  struct Log{int e=0,t=0,g=0,n=0;};
  Log step(int s){
    if(s<0){local(s);mix(s);}
    int k=link(x[n-1],x[0])?n-1:0;
    V v[220];int m=0;Log r;
    for(int i=0;i<n;i++){
      V u=x[k];k++;if(k==n)k=0;
      int l=link(u,x[k]);if(l){u.a+=x[k].a;u.b+=x[k].b;++i;k++;if(k==n)k=0;}
      int a=c(u.a),b=c(u.b);
      if(a&&b){
         int bit=1<<((u.a>>2)*3+(u.b>>2)); if(!l)r.t|=bit;
         if(l?l==(s==1?2:1):!(a==b&&a==(s==1?2:1))){r.e|=bit;if(a==3||b==3)r.g|=bit;}
      }
      if(!l&&a==b&&(a==1||a==2)){
          v[m+(a==2)]={u.a,0};v[m+(a==1)]={0,u.b};m+=2;
      }else v[m++]=u;
    }
    assert(m+4<220);n=m;copy(v,v+n,x);if(s>0){mix(s);local(s);}
    r.n=n;return r;
  }
};
using U=uint64_t;
const int K=8;
string axes[K]={"E+","E-","Epm","Tpm","ETpm","ENpm","Egpm","ETgpm"};
using L=State::Log;
U key(L a,L b,int k){
   if(k<2)return (k==0?a.e:b.e);
   U e=a.e+512*b.e,t=a.t+512*b.t,g=a.g+512*b.g;
   if(k==2)return e;
   if(k==3)return t;
   if(k==4)return e+(t<<18);
   if(k==5)return e+((a.n+256ULL*b.n)<<18);
   if(k==6)return e+(g<<18);
   return e+(t<<18)+(g<<36);
}
struct Fold{
  int cl[36]{},cnt=1,change=0;
  void add(L*p,L*q,int t,int k){
    if(cnt==36)return;
    U a[36];int b[36];int d=0;
    for(int i=0;i<36;i++){
      U x=key(p[i],q[i],k)+(U(cl[i])<<56);int j=0;
      for(;j<d&&a[j]!=x;j++);
      if(j==d)a[d++]=x;
      b[i]=j;
    }
    if(d!=cnt){change=t;cnt=d;copy(b,b+36,cl);}
  }
};
struct Total{long long all=0,classes=0,unique=0,unconfirmed=0,unc_cases=0;int last=0;string witness;int maxsize=1;long long hist[256]{};};
int main(int argc,char**argv){
 assert(argc==4);
 int end=atoi(argv[1]),H=atoi(argv[2]);assert(end<=20&&H>0&&H<=180);string dir=argv[3];
 ofstream out(dir+"/sweep.csv"),pairs(dir+"/ambiguous.csv"),dist(dir+"/depth.csv");
 out<<"N,readout,depth,starts,classes,unique,uncertified_starts,uncertified_classes,max_depth,witness,max_size\n";
 pairs<<"N,readout,size,proved,words,periods\n";
 dist<<"N,readout,depth,count_last_partition_change\n";
 vector<array<int,3>> perms;array<int,3> a={1,2,3};do{perms.push_back(a);}while(next_permutation(a.begin(),a.end()));
 for(int n=3;n<=end;n++){
  Total tot[K];int geo=0;
  for(int j=1;j<n;j++)for(int l=j+1;l<n;l++)for(int u=0;u<n;u++)for(int v=u+1;v<n;v++)for(int w=v+1;w<n;w++){
    ++geo;State z[36],p[36],q[36];int i=0,P[36]={};
    for(auto A:perms)for(auto B:perms){
      auto&t=z[i];t.n=n;fill(t.x,t.x+n,State::V{0,0});
      t.x[0].a=A[0];t.x[j].a=A[1]+4;t.x[l].a=A[2]+8;
      t.x[u].b=B[0];t.x[v].b=B[1]+4;t.x[w].b=B[2]+8;
      for(auto r:{&p[i],&q[i]}){r->n=n;copy(t.x,t.x+n,r->x);}
      i++;
    }
    Fold f[K];L A[36],B[36];
    for(int t=1;t<=H;t++){
      for(i=0;i<36;i++){
        A[i]=p[i].step(1);B[i]=q[i].step(-1);
        if(!P[i]&&p[i].same(z[i])){assert(q[i].same(z[i]));P[i]=t;}
      }
      bool done=true;
      for(int k=0;k<K;k++){f[k].add(A,B,t,k);done&=f[k].cnt==36;}
      if(done)break;
    }
    for(int k=0;k<K;k++){
      auto&c=f[k];auto&d=tot[k];d.all+=36;d.classes+=c.cnt;d.hist[c.change]++;
      if(c.change>d.last){d.last=c.change;d.witness=z[0].word();}
      int sizes[36]={};for(int a:c.cl)sizes[a]++;
      for(i=0;i<c.cnt;i++){
        if(sizes[i]==1){d.unique++;continue;}
        d.maxsize=max(d.maxsize,sizes[i]);bool proof=true;string words,periods;int m=-1;
        for(int r=0;r<36;r++)if(c.cl[r]==i){
          if(m<0)m=r;
          if(!P[r]||!P[m]||lcm(P[m],P[r])>H)proof=false;
          words+=z[r].word()+" ";periods+=to_string(P[r])+" ";
        }
        if(!proof){d.unconfirmed+=sizes[i];d.unc_cases++;}
        if(!proof||n<=6||k>=6)pairs<<n<<","<<axes[k]<<","<<sizes[i]<<","<<proof<<","<<words<<","<<periods<<"\n";
      }
    }
  }
  assert(geo==int((n-1)*(n-2)/2*n*(n-1)*(n-2)/6));
  for(int k=0;k<K;k++){auto&d=tot[k];
    out<<n<<","<<axes[k]<<","<<H<<","<<d.all<<","<<d.classes<<","<<d.unique<<","<<d.unconfirmed<<","<<d.unc_cases<<","<<d.last<<","<<d.witness<<","<<d.maxsize<<"\n";
    for(int h=0;h<=H;h++)if(d.hist[h])dist<<n<<","<<axes[k]<<","<<h<<","<<d.hist[h]<<"\n";
  }
  out.flush();dist.flush();pairs.flush();cerr<<n<<" "<<geo<<" "<<tot[2].unique<<"/"<<tot[2].all<<" "<<tot[2].unconfirmed<<" "<<tot[6].unique<<" "<<tot[6].last<<endl;
 }
}
