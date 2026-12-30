// G and G^-1. Full tagged E; output colours used only in the read-only mechanical audit.
#include <bits/stdc++.h>
using namespace std;
using Key=pair<int,int>;
struct V{int a,b;};
int c(int i){return i&3;}
int col(int i,bool hit,int s){
 int a=c(i);if(!a)return 0;
 return i-a+(hit?1+(a+(s<0))%3:(a==3?3:3-a));
}
int merge(V a,V b){
 if(!a.b&&!b.a&&c(a.a)==1&&c(b.b)==1)return 1;
 if(!a.a&&!b.b&&c(a.b)==2&&c(b.a)==2)return 2;
 return 0;
}
string wname(int m,int mask){
 string a="W";for(int i=1;i<m;i++)a+=((mask>>(i-1))&1)?'V':'U';return a;
}
struct State{
 vector<V> z,v;
 State(string name){
  int i=0,j=0;
  for(char q:name)for(char x:string("49")+(q=='W'?"4":q=='U'?"1":"5")+"550"){
    int u=x-48;int a=(u&1)+((u>>1)&2),b=((u>>1)&1)+((u>>2)&2);
    z.push_back({a?4*(i++)+a:0,b?4*(j++)+b:0});
  }
  assert(i==5*j&&j==name.size());
 }
 void L(int s){
    for(V&x:z){bool hit=x.a&&x.b;x.a=col(x.a,hit,s);x.b=col(x.b,hit,s);}
 }
 void Q(int s){
    if(s==1){int x=z[0].a;for(int i=1;i<(int)z.size();i++)z[i-1].a=z[i].a;z.back().a=x;}
    else {int x=z.back().a;for(int i=z.size()-1;i>0;i--)z[i].a=z[i-1].a;z[0].a=x;}
 }
 template<class Event>void step(int s,Event event){
    if(s<0){L(s);Q(s);}
    int n=z.size(),k=merge(z.back(),z.front())?n-1:0;
    v.clear();if(v.capacity()<z.size()+2)v.reserve(2*z.size()+4);
    for(int i=0;i<n;i++){
        V x=z[k];if(++k==n)k=0;
        int join=merge(x,z[k]);
        if(join){x.a|=z[k].a;x.b|=z[k].b;i++;if(++k==n)k=0;}
        int a=c(x.a),b=c(x.b);
        if(a&&b&&(join?join==(s==1?2:1):!(a==b&&a==(s==1?2:1))))event(x.a/4,x.b/4,a,b);
        if(!join&&a==b&&(a==1||a==2)){
            V first={x.a,0},second={0,x.b};if(a==2)swap(first,second);
            v.push_back(first);v.push_back(second);
        }else v.push_back(x);
    }
    z.swap(v);if(s>0){Q(s);L(s);}
 }
};
// Named B sees A_j in order 5B+1,5B+2, ... . Verify in the run; its pulse train then has all the pair times for that B.
struct Trace{
 string name;
 State u;
 vector<int> count,ac;
 explicit Trace(string n):name(n),u(n),count(n.size()),ac(n.size()*5){}
};
struct Partition{
 vector<int> labels;int classes=1,last=-1,unique=0;
 Partition(int n):labels(n){}
 int refine(const vector<int>&keys,int t){
    int n=keys.size();if(classes==n)return n;
    vector<int> order(n);iota(order.begin(),order.end(),0);
    sort(order.begin(),order.end(),[&](int a,int b){return tie(labels[a],keys[a])<tie(labels[b],keys[b]);});
    int d=0,l=-1,y=-1,sz=0;unique=0;
    for(int i:order){
      if(labels[i]!=l||keys[i]!=y){
        if(sz==1)unique++;
        l=labels[i];y=keys[i];d++;sz=0;
      }
      labels[i]=d-1;sz++;
    }
    if(sz==1)unique++;
    if(d>classes)last=t;classes=d;return d;
 }
};
int main(int argc,char**argv){
 assert(argc==4);int mmax=atoi(argv[1]),maxlocal=atoi(argv[2]);string path=argv[3];
 ofstream o(path+"/wave.csv"),h(path+"/history.csv"),p(path+"/open.csv");
 o<<"m,starts,channel,horizon,classes,unique,last_j\n";h<<"m,j,classes,unique\n";p<<"m,channel,x,y\n";
 assert(mmax<=20&&maxlocal<=mmax);
 for(int m=2;m<=mmax;m++){
    int n=1<<(m-1),n0=m<=maxlocal?6:1,H=m<=maxlocal?max(750,25*m*m):m*100;
    vector<Trace> u;u.reserve(n);
    for(int i=0;i<n;i++)u.emplace_back(wname(m,i));
    vector<Partition> classes(n0,Partition(n));vector<vector<int>> data(n0,vector<int>(n));
    vector<string> chan={"E","B0","Bm2","A2","A2B0","A2Bm2"};
    int t=0;
    for(;t<H;t++){
        for(int i=0;i<n;i++){
          auto&f=u[i];int mask=0,ma=0,pair0=0,pair2=0;
          f.u.step(1,[&](int a,int b,int x,int y){
             assert(a==(5*b+1+f.count[b])%(5*m));f.count[b]++;
             assert(b==((a+5*m-1)/5+m-(f.ac[a]%m))%m);f.ac[a]++;
             assert(!(mask>>b&1));mask|=(1<<b);
             if(a==2){ma=1;pair0=b==0;pair2=b==m-2;}
          });
          data[0][i]=mask;
          if(n0>1){data[1][i]=mask&1;data[2][i]=mask>>(m-2)&1;data[3][i]=ma;data[4][i]=pair0;data[5][i]=pair2;}
        }
        bool done=true;
        for(int j=0;j<n0;j++)if(classes[j].refine(data[j],t)<n)done=false;
        if(classes[0].last==t)h<<m<<","<<t<<","<<classes[0].classes<<","<<classes[0].unique<<"\n";
        if(done){t++;break;}
    }
    for(int j=0;j<n0;j++){
        auto&f=classes[j];o<<m<<","<<n<<","<<chan[j]<<","<<t<<","<<f.classes<<","<<f.unique<<","<<f.last<<"\n";
        if(f.classes!=n){
          map<int,string> seen;int r=0;
          for(int i=0;i<n;i++)if(seen.count(f.labels[i])){
             p<<m<<","<<chan[j]<<","<<seen[f.labels[i]]<<","<<u[i].name<<"\n";if(++r==10)break;
          }else seen[f.labels[i]]=u[i].name;
        }
    }
    cerr<<m<<" "<<n<<" "<<classes[0].classes<<" "<<classes[0].last<<" "<<t<<endl;
    o.flush();p.flush();h.flush();
 }
}
