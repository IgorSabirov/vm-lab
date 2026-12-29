#include <bits/stdc++.h>
using namespace std;
using i64=long long;
constexpr int CAP=2400;
const string names="FYVXSG"; // first half singles identity, second swap. contacts id,swap,cycle
using u=unsigned short;
constexpr int AM=5+0xf0,BM=10+0xf00;
bool merge(int m,int n){return (m==1&&n==2)||(m==8&&n==4);}
unsigned char change[2][6][16],raw[2][6][16];
void table(){
 for(int b:{0,1})for(int l=0;l<6;l++)for(int m=0;m<16;m++){
  bool hit=(m&5)&&(m&10);
  int act=hit?l%3:l/3, v=0;
  for(int k=0;k<2;k++){
   int c=((m>>k)&1)+2*((m>>(2+k))&1);
   if(c&&act==2)c=1+(c+(b?1:0))%3;
   else if(c&&act==1)c=(c==3)?3:3-c;
   v|=((c&1)+4*(c>>1))<<k;
  }
  int r=m%4,x=m/4;
  int w=(act==0?m:act==1?x+4*r:b?(r^x)+4*r:x+4*(r^x));
  assert(w==v);change[b][l][m]=v;raw[b][l][m]=w;
 }
}
struct Clock{
 int last=-1,prev=-1,trip=0,eq=0,neg=0,zero=0;
 void add(int t,int P){
  if(prev>=0){int d=t-2*last+prev;trip++;eq+=d==P;neg+=d<0;zero+=d==0;}
  prev=last;last=t;
 }
};
struct Tot{int sp=0,mg=0,down=0,flat=0,eligible=0,all=0,trips=0,eq=0,neg=0,zero=0;};
struct Run{short lens[257];Tot st[3];};
struct Set{int p=0,q=0;Run a[6];};
// Direct control uses a fresh byte array, no labels or clocks.
int bare(const unsigned char *in,unsigned char*out,const unsigned char*c,int n,int b){
 unsigned char tmp[CAP];auto y=b?tmp:out;
 if(b){
  unsigned char prev=c[in[n-1]]&5;
  for(int i=0;i<n;i++){unsigned char z=c[in[i]];tmp[i]=prev+(z&10);prev=z&5;}
 }else y=const_cast<unsigned char*>(in);
 auto buf=b?out:tmp;
 int seam=merge(y[n-1],y[0]),j=0;
 if(seam)buf[j++]=y[n-1]+y[0];
 for(int i=seam;i<n-seam;i++){
   int m=y[i];
   if(m==3){buf[j++]=1;buf[j++]=2;}
   else if(m==12){buf[j++]=8;buf[j++]=4;}
   else if(i+1<n-seam && merge(m,y[i+1]))buf[j++]=m+y[++i];
   else buf[j++]=m;
 }
 if(!b){
  tmp[j]=tmp[0];
  for(int k=0;k<j;k++)out[k]=c[(tmp[k]&10)+(tmp[k+1]&5)];
 }
 return j;
}
void compute(string word,int b,int T,Set&r,int count){
 int A=0,B=0;
 for(char h:word){
  int m=isdigit(h)?h-'0':h-'A'+10;
  if(m&5)A++;
  if(m&10)B++;
 }
 int P=A*B;
 r.p=A;r.q=B;
 for(int l=0;l<6;l++){
  if(count==3&&(l==1||l==2||l==3))continue;
  u tagged[CAP],work[CAP];unsigned char plain[CAP],alt[CAP];
  int n=word.size(),a=0,g=0;
  for(int i=0;i<n;i++){
    int m=isdigit(word[i])?word[i]-48:word[i]-55;
    plain[i]=m;tagged[i]=m+((m&5)?(++a<<4):0)+((m&10)?(++g<<8):0);
  }
  Clock clk[81];auto&res=r.a[l];res.lens[0]=n;
  auto ic=plain,oc=alt;u*x=tagged,*y=work;
  int plus=0,minus=0,down=0,flat=0;
  auto rule=change[b][l];
  for(int t=0;t<T;t++){
   int n0=bare(ic,oc,raw[b][l],n,b);swap(ic,oc);
   if(b){
    int a=(x[n-1]&AM&~15)|(rule[x[n-1]&15]&5);
    for(int j=0;j<n;j++){
     int m=(x[j]&~15)|rule[x[j]&15];x[j]=a|(m&BM);a=m&AM;
    }
   }
   int js=0,sp=0,mg=0;
   bool seam=merge(x[n-1]&15,x[0]&15);
   if(seam){y[js++]=x[0]|x[n-1];mg++;}
   for(int j=seam;j<n-seam;j++){
     int w=x[j],m=w&15;
     if((m&5)&&(m&10)){
        int k=(((w>>4)&15)-1)*B+(w>>8)-1;
        assert(k>=0&&k<P);clk[k].add(t,P);
     }
     if(m==3||m==12){
       int z=w&(m==3?AM:BM);y[js++]=z;y[js++]=w^z;sp++;
     }else if(j+1<n-seam&&merge(m,x[j+1]&15)){y[js++]=w|x[++j];mg++;}
     else y[js++]=w;
   }
   assert(js==n+sp-mg&&js==n0);
   if(!b){
      y[js]=y[0];for(int j=0;j<js;j++){
       int v=(y[j]&BM)|(y[j+1]&AM);
       y[j]=(v&~15)|rule[v&15];assert((y[j]&15)==ic[j]);
      }
   }else for(int j=0;j<js;j++)assert((y[j]&15)==ic[j]);
   plus+=sp;minus+=mg;down+=sp<mg;flat+=sp==mg;
   n=js;swap(x,y);res.lens[t+1]=n;
   if(t+1==64||t+1==128||t+1==256){
    auto&z=res.st[t+1==64?0:t+1==128?1:2];z.sp=plus;z.mg=minus;z.down=down;z.flat=flat;
    for(int i=0;i<P;i++){
      auto&c=clk[i];z.eligible+=c.trip>0;z.all+=c.trip>0&&c.eq==c.trip;
      z.trips+=c.trip;z.eq+=c.eq;z.neg+=c.neg;z.zero+=c.zero;
    }
   }
  }
 }
}
bool leader(string s){return [&](){for(unsigned i=1;i<s.size();i++)if(s.substr(i)+s.substr(0,i)<s)return false;return true;}();}
vector<string> inputs(int batch){
 vector<string> res;
 if(!batch){
  for(int n=1;n<=9;n++)for(int i=0;i<1<<(2*n);i++){
   string z;int comb=0;for(int j=0;j<n;j++){int m=(i>>(2*j))&3;z+=char(48+m);comb|=m;}
   if(comb==3&&(z+z).find("12")==string::npos&&leader(z))res.push_back(z);
  }
 }else{
  vector<int> two,zero{0};for(int i=0;i<128;i++)if(__builtin_popcount(i)==2)two.push_back(i);
  auto high=batch==2?two:zero;
  for(int a:two)for(int b:two)for(int c:high)for(int d:high){
    string z;for(int i=0;i<7;i++)z+="0123456789ABCDEF"[((a>>i)&1)+2*((b>>i)&1)+4*((c>>i)&1)+8*((d>>i)&1)];
    if(leader(z))res.push_back(z);
  }
 }
 sort(res.begin(),res.end());
 assert((int)res.size()==(!batch?22201:batch==1?63:27783));return res;
}
#ifndef NO_MAIN
int main(int argc,char**argv){
 string dir=argv[1];table();
 ofstream rows(dir+"/per_start.csv"),hist(dir+"/geo.csv"),diff(dir+"/first.csv");
 rows<<"word,sign,law,p,q,T,L,splits,merges,down,flat,eligible,all_equal_P,triples,eqP,negative,zero\n";
 diff<<"word,sign,T,F_S,F_V,S_G,F_G,V_G,F_X,F_Y,X_G,Y_G\n";
 hist<<"layers,law,s,t,L,A,B,count\n";
 for(int batch=0;batch<3;batch++){
  auto words=inputs(batch);int N=words.size();
  for(int b=0;b<2;b++){
    int s=b?-1:1;vector<Set> out(N);
    #pragma omp parallel for schedule(dynamic,64)
    for(int i=0;i<N;i++)compute(words[i],b,batch?64:256,out[i],batch?3:6);
    if(batch){
     for(int l:{0,4,5}){
      map<array<int,4>,int> bins;
      for(auto&r:out)for(int t=0;t<=64;t++)bins[{t,r.a[l].lens[t],r.p,r.q}]+=7;
      for(auto&[k,v]:bins)hist<<(batch==1?2200:2222)<<','<<(l==0?(batch==1?"C1":"C2"):string(1,names[l]))<<','<<s<<','<<k[0]<<','<<k[1]<<','<<k[2]<<','<<k[3]<<','<<v<<'\n';
     }
    }else for(int i=0;i<N;i++){
      auto&r=out[i];diff<<words[i]<<','<<s<<",256";
      for(string pair:{"FS","FV","SG","FG","VG","FX","FY","XG","YG"}){
       int f=0;for(int t=1;t<=256;t++)if(r.a[names.find(pair[0])].lens[t]!=r.a[names.find(pair[1])].lens[t]){f=t;break;}
       diff<<','<<f;
      }diff<<'\n';
      for(int l=0;l<6;l++)for(int k=0;k<3;k++){
       auto& z=r.a[l].st[k];int T=64<<k;
       rows<<words[i]<<','<<s<<','<<names[l]<<','<<r.p<<','<<r.q<<','<<T<<','<<r.a[l].lens[T]<<','<<z.sp<<','<<z.mg<<','<<z.down<<','<<z.flat<<','<<z.eligible<<','<<z.all<<','<<z.trips<<','<<z.eq<<','<<z.neg<<','<<z.zero<<'\n';
      }
    }
    cerr<<batch<<' '<<s<<' '<<N<<" ok\n";
  }
 }
}
#endif
