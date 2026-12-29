#include <bits/stdc++.h>
using namespace std;
using ll=long long;
struct Cell {int m=0,a=-1,b=-1;};
using Ring=vector<Cell>;
const char *hexit="0123456789ABCDEF";
int cv(int x){return strchr(hexit,x)-hexit;}
int trans[16];
void setlaw(char l,int s){
 for(int m=0;m<16;m++){
  auto act=[&](int c){
   if(l=='C'||!c)return c;
   if(l=='G'&&(m&5)&&(m&10))return 1+(c-1+(s==1?1:2))%3;
   return c==3?3:3-c;
  };
  int a=act((m&1)+((m&4)/2)),b=act((m&2)/2+((m&8)/4));
  trans[m]=(a%2)+2*(b%2)+4*(a/2)+8*(b/2);
 }
}
Ring init(string z,int& a,int& b){
 Ring x;a=b=0;for(char h:z){int m=cv(h);x.push_back({m,(m&5)?a++:-1,(m&10)?b++:-1});}return x;
}
void stream(Ring&x,int s){
 int n=x.size();Cell f=x[0];
 for(int i=0;i<n;i++){
   Cell v=i+1==n?f:x[i+1],u=x[i];
   if(s<0){ u.m=trans[u.m];v.m=trans[v.m];swap(u,v); }
   int m=(v.m&5)|(u.m&10);
   x[i]={s<0?m:trans[m],v.a,u.b};
 }
}
bool joins(int a,int b){return (a==1&&b==2)||(a==8&&b==4);}
void geom(Ring&x,Ring&tmp,int&spl,int&mer){
 spl=mer=0;tmp.clear();int n=x.size();
 if(joins(x.back().m,x[0].m))rotate(x.begin(),x.end()-1,x.end());
 for(int i=0;i<n;i++){
   Cell u=x[i];
   if(u.m==3||u.m==12){
     Cell a{u.m&5,u.a,-1},b{u.m&10,-1,u.b};if(u.m==12)swap(a,b);
     tmp.push_back(a);tmp.push_back(b);spl++;
   }else if(i+1<n&&joins(u.m,x[i+1].m)){
     Cell v=x[++i];tmp.push_back({u.m+v.m,max(u.a,v.a),max(u.b,v.b)});mer++;
   }else tmp.push_back(u);
 }
 x.swap(tmp); assert((int)x.size()==n+spl-mer);
}
struct Clock {
 int n=0,last=-5,prev=-5,bad=0,zero=0,neg=0,eq=0,lo=INT_MAX,hi=INT_MIN,first=0;
 void hit(int t,int P){
   if(n>=2){int d=t-2*last+prev;lo=min(lo,d);hi=max(hi,d);
     if(n==2)first=d;
     if(d==P)eq++;else bad++;
     if(d==0)zero++;
     if(d<0)neg++;
   }
   prev=last;last=t;n++;
 }
};
struct Sum {
 ll paths=0,pairs=0,eligible=0,all=0,trips=0,equal=0,zeros=0,negs=0,constant=0,first=0,full=0,paths3=0,pathsAll=0,pathsAnyBad=0,validOnce=0,contradict=0,more=0;
 void add(Clock *c,int P,int w){
  pairs+=w*P;paths+=w;int ok=0,cover=0;
  for(int i=0;i<P;i++){
    auto& r=c[i];if(r.n<3)continue;
    cover++;eligible+=w;trips+=w*(r.n-2);zeros+=r.zero*w;negs+=r.neg*w;equal+=r.eq*w;
    if(r.first==P)first+=w;
    if(!r.bad){all+=w;ok++;}
    if(r.n>=4){
      more+=w;
      if(r.lo==r.hi)constant+=w;
      if(r.first==P){validOnce+=w;if(r.bad)contradict+=w;}
    }
  }
  if(cover) paths3+=w;
  if(cover==P)full+=w;
  if(ok==P)pathsAll+=w;
  if(cover>ok)pathsAnyBad+=w;
 }
};
struct Stats{
 ll words=0,L=0,sp=0,mg=0,down=0,flat=0,noM=0;
 Sum rec[5],clean[5];
};
using Key=tuple<string,string,int,int>;
map<Key,Stats> result;
map<tuple<string,string,int,int,int,int,int>,ll> hist;
ofstream raw;
string lawname(char l,const string& batch){return l=='C'?(batch=="2222"?"C2":"C1"):string(1,l);}
void run(const string& z,char law,int sign,int T,string batch,int w){
 string label=lawname(law,batch);setlaw(law,sign);
 int p,q;Ring x=init(z,p,q),tmp;int P=p*q;
 Clock clocks[5][81]{};int splits=0,merges=0,downs=0,flats=0;
 assert(P>0&&P<=81);
 auto observe=[&](int k,int t){
  for(auto c:x)if(c.a>=0&&c.b>=0){
   int i=c.a*q+c.b;
   assert(i>=0&&i<P);
   clocks[k][i].hit(t,P);
   if(k==0){
    if(c.m==3||c.m==12)clocks[2][i].hit(t,P);
    if(clocks[0][i].prev!=t-1)clocks[3][i].hit(t,P);
   }
  }
 };
 for(int t=0;t<=T;t++){
   if(t<=64&&batch!="base")hist[{batch,label,sign,t,(int)x.size(),p,q}]+=w;
   if(t==T){
     Ring now=x;if(sign<0)stream(now,-1);
     for(int i=0;i<P;i++)if(clocks[0][i].last==T-1){
       bool still=false;
       for(auto u:now)if(u.a>=0&&u.b>=0&&u.a*q+u.b==i){still=true;break;}
       if(!still)clocks[4][i].hit(T-1,P);
     }
   }
   if(t==64||t==128||t==256){
     Stats& f=result[{batch,label,sign,t}];f.words+=w;f.L+=w*x.size();
     f.sp+=w*splits;f.mg+=w*merges;f.down+=w*downs;f.flat+=w*flats;f.noM+=w*(merges==0);
     for(int k=0;k<5;k++){
       f.rec[k].add(clocks[k],P,w);
       if(!merges)f.clean[k].add(clocks[k],P,w);
     }
     if(t==T&&batch=="base"){
       Sum tmpf;tmpf.add(clocks[0],P,1);
       raw<<z<<','<<label<<','<<sign<<','<<p<<','<<q<<','<<t<<','<<x.size()<<','<<splits<<','<<merges<<','<<downs<<','<<tmpf.eligible<<','<<tmpf.all<<','<<tmpf.trips<<','<<tmpf.equal<<','<<tmpf.negs<<','<<tmpf.zeros<<'\n';
     }
   }
   // Slice T is used as look-ahead only to close the final run of contacts.
   if(t==T)break;
   observe(1,t);
   if(sign<0)stream(x,-1);
   observe(0,t);
   // Determine the END of a sequence by testing whether this pair is still together at t.
   for(int i=0;i<P;i++){
     auto& c=clocks[0][i];
     if(c.last!=t-1)continue;
     clocks[4][i].hit(t-1,P);
   }
   if(t==T)break;
   int a,b;geom(x,tmp,a,b);if(sign>0)stream(x,1);
   splits+=a;merges+=b;downs+=(a<b);flats+=(a==b);
   assert((int)x.size()==(int)z.size()+splits-merges);
 }
}
void collect(){
 for(int n=1;n<=9;n++){
  for(int i=0;i<(1<<(2*n));i++){
   string z;bool a=false,b=false;for(int j=0;j<n;j++){int m=i>>(2*j)&3;z+=hexit[m];a|=m&1;b|=m&2;}
   if(!a||!b||(z+z).find("12")!=string::npos)continue;
   bool ok=true;for(int j=1;j<n;j++)if((z+z).compare(j,n,z)<0){ok=false;break;}
   if(ok)for(int d:{1,-1})for(char l:string("CG"))run(z,l,d,256,"base",1);
  }
 }
}
void control(){
 vector<int> two;for(int j=1;j<128;j++)if(__builtin_popcount(j)==2)two.push_back(j);
 for(int a:two)for(int b:two)for(int c:two)for(int d:two){
   for(bool layer:{false,true}){
    if(!layer&&(c!=two[0]||d!=two[0]))continue;
    string z;
    for(int j=0;j<7;j++)z+=hexit[((a>>j)&1)+2*((b>>j)&1)+(layer?4*((c>>j)&1)+8*((d>>j)&1):0)];
    bool ok=true;for(int j=1;j<7;j++)if((z+z).compare(j,7,z)<0){ok=false;break;}
    if(ok)for(int s:{1,-1})for(char l:string("CSG"))run(z,l,s,64,layer?"2222":"2200",7);
   }
 }
}
#ifndef NO_MAIN
int main(int argc,char**argv){
 string dir=argv[1];raw.open(dir+"/runs.csv");
 raw<<"word,law,sign,p,q,T,L,splits,merges,down,eligible,all_equal_P,triples,eqP,negative,zero\n";
 control();collect();
 ofstream o(dir+"/metrics.csv"),g(dir+"/geometry.csv"),h(dir+"/hist.csv");
 g<<"sample,law,sign,T,runs,sumL,splits,merges,down,flat,no_merger_runs\n";
 o<<"sample,law,sign,T,clock,subset,runs,pairs,atleast3,all_equal_P,triples,eqP,zero,negative,constant_atleast4,first_eqP,runs_cover_all_pairs,runs_any_triple,runs_all_pairs_ok,runs_any_failure,first_eqP_atleast4,later_failure,atleast4\n";
 h<<"layers,law,s,t,L,A,B,count\n";for(auto& [k,x]:hist){auto& [b,l,s,t,n,p,q]=k;h<<b<<','<<l<<','<<s<<','<<t<<','<<n<<','<<p<<','<<q<<','<<x<<'\n';}
 for(auto& [k,f]:result){
   auto& [b,l,s,t]=k;string name=b+","+l+","+to_string(s)+","+to_string(t)+",";
   g<<name<<f.words<<','<<f.L<<','<<f.sp<<','<<f.mg<<','<<f.down<<','<<f.flat<<','<<f.noM<<'\n';
   int i=0;for(auto mode:{"preI","integer","split","first","last"}){
    // "last" is fully closed at T=256 or T=64 in the matched controls.
    if(i==4&&b=="base"&&t<256)break;
    for(bool clean:{false,true}){
      auto& r=clean?f.clean[i]:f.rec[i];o<<name<<mode<<','<<(clean?"no_mergers":"all")<<','<<r.paths<<','<<r.pairs<<','<<r.eligible<<','<<r.all<<','<<r.trips<<','<<r.equal<<','<<r.zeros<<','<<r.negs<<','<<r.constant<<','<<r.first<<','<<r.full<<','<<r.paths3<<','<<r.pathsAll<<','<<r.pathsAnyBad<<','<<r.validOnce<<','<<r.contradict<<','<<r.more<<'\n';
    }i++;
   }
 }
}
#endif
