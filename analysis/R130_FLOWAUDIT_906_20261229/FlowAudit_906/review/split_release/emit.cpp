// Coordinates modulo N measured against A motion. B0 stays at origin.
// No input coefficients or certificate data.  Advance by a single step near
// contact and use exact transposition parity over empty stretches.
#include <bits/stdc++.h>
using namespace std;
using ll=long long;
int mod(int x,int n){return x<0?x+n:x>=n?x-n:x;}
const string dig="0123456789ABCDEF";
ofstream out,counts,snap;
struct Ring {
  int n,p,q,m,sg,law; vector<int>x,c; ll t=0;int seq=0;
  vector<vector<ll>>T,E;
  int color(int u,bool hit){if(law=='F')return u; if(law=='G'&&hit)return 1+(u-1+(sg==1?1:2))%3;return u==3?3:3-u;}
  string seed;
  Ring(string w,int s,char l):n(w.size()),sg(s),law(l),seed(w){
    for(int a=0;a<2;a++){
      for(int i=0;i<n;i++){
        int u=dig.find(w[i])>>a; int k=(u&1)+((u>>1)&2);
        if(k){x.push_back(mod(i*s,n)); c.push_back(k);}
      }
      if(!a)p=x.size();
    }
    m=x.size();q=m-p;assert(p>0&&q>0);
    E.resize(p*q);T.resize(p*q);
    int b=x[p];for(int&i:x)i=mod(i-b,n);
    if(sg<0){colors();move();}
  }
  void colors(){
    vector<int>hit(m);
    for(int i=0;i<p;i++)for(int j=p;j<m;j++)if(x[i]==x[j])hit[i]=hit[j]=1;
    for(int i=0;i<m;i++)c[i]=color(c[i],hit[i]);
  }
  void move(){for(int j=0;j<p;j++)x[j]=mod(x[j]-1,n);}
  void step(){
    bool near=false;
    int d=n;
    vector<int>busy(m);
    for(int i=0;i<p;i++)for(int j=p;j<m;j++){
      int u=mod(x[i]-x[j],n);
      if(!u)busy[i]=busy[j]=1;
      if(u<=1||u==n-1)near=true;
      d=min(d,u);
    }
    if(!near){
      int dt=d-1;assert(dt>=1);
      for(int a=0;a<p;a++)x[a]=mod(x[a]-dt,n);
      if(dt%2)for(int&i:c)i=color(i,false);
      t+=dt;return;
    }
    int outc=sg==1?1:2;
    vector<array<int,3>>edits;int start=0;
    for(int i=0;i<p;i++)for(int j=p;j<m;j++){
      int a=i*q+j-p;
      if(x[i]==x[j]){
        T[a].push_back(t);
        if(!(c[i]==c[j]&&c[i]==3-outc))E[a].push_back(t);
      }
      if(c[i]!=c[j]||c[i]==3)continue;
      int l=i,r=j;if(c[i]!=outc)swap(l,r);
      if(x[l]==x[r])edits.push_back({l,r,1});
      else if(!busy[l]&&!busy[r]&&mod(x[l]+1,n)==x[r]){
        if(l==j)E[a].push_back(t);
        edits.push_back({l,r,-1});
        if(x[r]==0)start=1;
      }
    }
    vector<int>v=x;
    for(int&i:v)i=mod(i+start,n);
    x=v;
    for(auto [l,r,d]:edits){
      for(int j=0;j<m;j++)if(v[j]>v[l])x[j]+=d;
      if(d==1)x[r]++;
      n+=d;
    }
    int b=x[p];for(int&i:x)i=mod(i-b,n);
    if(sg>0){move();colors();}else{colors();move();}
    t++;
  }
  void run(string group){
    const size_t cap = (sg==1 && (seed=="1333" || seed=="2333")) ? 8448 : 1280;
    auto enough=[&](){
      for(int i=0;i<p*q;i++)if(E[i].size()<cap||T[i].size()<cap)return false;
      return true;
    };
    for(int r=0;r<2000000;r++){
      if(r%32==0&&(enough()||(cap==1280 && all_of(E.begin(),E.end(),[](auto&v){return v.size()>=4096;}))))break;
      step();
      if(r==1999999)throw runtime_error("missing passes");
    }
    string key=group+","+seed+","+char(law)+","+to_string(sg)+",";
    for(int i=0;i<p;i++)for(int j=0;j<q;j++){
      int k=i*q+j;
      counts<<key<<i<<','<<j<<','<<t<<','<<n<<','<<T[k].size()<<','<<E[k].size()<<"\n";
      for(int r=0;r<2;r++){
        out<<key<<i<<','<<j<<','<<(r?'E':'T');
        auto &v=r?E[k]:T[k];for(int a=0;a<(int)min(v.size(),cap);a++)out<<','<<v[a];
        out<<"\n";
      }
    }
  }
};
int main(int argc,char**argv){
  string dir=argv[1];
  out.open(dir+"/timestamps.csv");counts.open(dir+"/stop.csv");
  out<<"cohort,word,law,sign,A,B,channel,then_times\n";
  counts<<"cohort,word,law,sign,A,B,stop,L,NT,NE\n";
  vector<string> base={"2330","2303","23302330","906","906834","3","33"};
  for(string z:base)for(int s:{1,-1}){
    if(s==1&&z.find_first_not_of("0123")==string::npos)Ring(z,s,'F').run("main");
    for(char l:string("SG"))Ring(z,s,l).run("main");
  }
  for(int d:{4,8}){string w;for(int i=0;i<d;i++)w+="906";Ring(w,-1,'G').run("alias");}
  for(int k=1;k<=4;k++)for(int a=0;a<1<<(2*k);a++){
    string z;for(int j=0;j<k;j++)z+=dig[a>>(2*j)&3];
    if(z.find_first_of("13")==string::npos||z.find_first_of("23")==string::npos)continue;
    bool ok=true;
    for(int j=1;j<k;j++)if((z+z).compare(j,k,z)<0)ok=false;
    for(auto u:base)if(u.size()==z.size()&&(u+u).find(z)!=string::npos)ok=false;
    if(ok)for(int s:{1,-1})Ring(z,s,'G').run("extra");
  }
}
