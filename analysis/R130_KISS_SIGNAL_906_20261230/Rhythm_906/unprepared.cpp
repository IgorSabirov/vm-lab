// All 9^6 colour assignments on the same initial occupancy. No input tags in the filter.
#define REUSE_RING
#include "source/control.cpp"
#include <map>
#include <fstream>
#include <sstream>
using namespace std;
using D=array<int,2>;
string names="3679BCDEF";
struct Bin {int n=0;string w; void add(const string &s){if(!n)w=s;n++;}};
int shift(int v,int s){return (v-1+300+s)%3+1;}
int L(int x,int s){
 int a=A(x),b=B(x);
 if(a&&b)return m(shift(a,s),shift(b,s));
 return m(a==0||a==3?a:3-a,b==0||b==3?b:3-b);
}
int pass(P a,P b,int s){
 for(int i=0;i<4;i++)if(shift(a[i],s)!=b[i])return 0;
 return 1;
}
int main(){
 int plus[16],minus[16];
 for(int v=0;v<16;v++){plus[v]=L(v,1);minus[v]=L(v,-1);}
 using Key=array<int,9>;
 map<Key,Bin> summary;
 map<array<int,3>,int> lengths;
 ofstream ok("data/extra.csv");
 ok<<"word,sign,prep,stable,len_prefix,first,second,both,match46,initial,mid,final\n";
 auto txt=[](P a){return to_string(a[0]*1000+a[1]*100+a[2]*10+a[3]);};
 for(int k=0;k<531441;k++){
  Ring origin;int r=k;string w;int nA=0,nB=0;
  for(int j=0;j<6;j++){
   if(j%3==0){origin.push_back({0,-1,-1});w+="0";}
   char c=names[r%9];r/=9;w+=c;
   int u=c>'9'?c-'A'+10:c-'0';
   if(j%3==1){nA|=1<<A(u);nB|=1<<B(u);}
   origin.push_back({u,j,j});
  }
  bool frame=w[1]=='9'&&w[3]=='6'&&w[5]=='9'&&w[7]=='6';
  bool prep=frame&&w[2]!='C'&&w[2]!='3'&&w[6]!='C'&&w[6]!='3';
  bool stable=frame&&!(nA&nB&6);
  P x=read4(origin);int prev=-1;
  for(int s:{1,-1}){
   Ring z=origin,q;z.reserve(64);q.reserve(64);
   int pre=0;P u;
   for(int j=1;j<=46;j++){
    if(s<0){
      for(Cell &cell:z)cell.s=minus[cell.s];
      transport(z,q,s);inter(q,z);
    }else{
      inter(z,q);transport(q,z,s);
      for(Cell &cell:z)cell.s=plus[cell.s];
    }
    if(pre==j-1&&z.size()==((s*j+300)%3==2?6:8))pre++;
    if(j==23)u=read4(z);
   }
   P v=read4(z);
   int e=pass(x,u,s*23),f=pass(u,v,s*23),g=pass(x,v,s*46);
   summary[Key{s,frame,prep,stable,pre,e,f,e*f,g}].add(w);
   if(prep||e*f||pre==46)ok<<w<<','<<s<<','<<prep<<','<<stable<<','<<pre<<','<<e<<','<<f<<','<<e*f<<','<<g<<','<<txt(x)<<','<<txt(u)<<','<<txt(v)<<'\n';
   if(s>0)prev=pre;else lengths[{prev,pre,stable}]++;
  }
 }
 ofstream len("data/length_pairs.csv");
 len<<"forward_prefix,reverse_prefix,stable,n\n";
 for(auto [k,n]:lengths)len<<k[0]<<','<<k[1]<<','<<k[2]<<','<<n<<'\n';
 cout<<"sign,frame,prep,stable,len_prefix,first,second,both,match46,n,example\n";
 for(auto &[k,r]:summary){for(int i:k)cout<<i<<',';cout<<r.n<<','<<r.w<<'\n';}
}
