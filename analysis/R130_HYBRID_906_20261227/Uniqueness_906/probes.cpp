// g++ -std=c++17 -O3 probes.cpp -o probes && ./probes > probes.txt
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
using namespace std;
constexpr int K=40;
using Table=array<int,16>;
struct Word{
 int n; int a[2*K+8];
 Word(int x,int y):n(2){a[0]=x;a[1]=y;}
 void I(){
  int b[2*K+8],m=0;int start=0;
  if(n>1 && ((a[0]==2 && a[n-1]==1)||(a[0]==4 && a[n-1]==8)))start=n-1;
  for(int j=0;j<n;j++){
   int i=(start+j)%n,x=a[i], y=a[(i+1)%n];
   if(x==3){b[m++]=1;b[m++]=2;}
   else if(x==12){b[m++]=8;b[m++]=4;}
   else if((x==1&&y==2)||(x==8&&y==4)){b[m++]=x+y;j++;}
   else b[m++]=x;
  }
  n=m;for(int i=0;i<n;++i)a[i]=b[i];
 }
 void fwd(const Table &p){
  I(); a[n]=a[0];
  for(int i=0;i<n;i++)a[i]=p[(a[i]&10)|(a[i+1]&5)];
 }
 void rev(const Table &q){
  for(int i=0;i<n;i++)a[i]=q[a[i]];
  a[n]=a[0];
  for(int i=0;i<n;i++)a[i]=(a[i]&5)|(a[i+1]&10);
  I();
 }
};
struct Probe{
 int x,y;
 int f[K],b[K],cnt[K]={},joint[K]={};
 Probe(int a,int d):x(a),y(d){
  Table t{},u{};
  for(int s=0;s<16;s++){
   int e=((s&5)!=0 && (s&10)!=0);
   t[s]=(s>>2)|(((s&3)^(e*(s>>2)))<<2);u[t[s]]=s;
  }
  Word z(x,y),w(x,y);
  for(int j=0;j<K;j++){
   z.fwd(t);w.rev(u);f[j]=z.n;b[j]=w.n;
  }
 }
 void check(const Table &p,const Table &q,bool x1){
  Word z(x,y),w(x,y);
  for(int j=0;j<K;j++){
   z.fwd(p);if(z.n!=f[j])break;
   w.rev(q);if(w.n!=b[j])break;
   cnt[j]++;joint[j]+=x1;
  }
 }
 void show(){
  cout<<"mask "<<hex<<uppercase<<x<<y<<dec<<"\n";
  cout<<"radius Nplus Nminus solo plus_X1_radius4\n";
  for(int j=0;j<K;j++)cout<<j+1<<" "<<f[j]<<" "<<b[j]<<" "<<cnt[j]<<" "<<joint[j]<<"\n";
 }
};
int main(){
 array<int,3> A{1,4,5},B{2,8,10};
 array<int,9> C{3,6,7,9,11,12,13,14,15};
 auto a=A;auto b=B;auto c=C;
 Table p{},q{};
 Probe p46(4,6),p19(1,9),p7E(7,14);
 long total=0,totalx=0;
 do{do{
  for(int j=0;j<3;j++){p[A[j]]=a[j];p[B[j]]=b[j];}
  do{
   for(int j=0;j<9;j++)p[C[j]]=c[j];
   for(int j=0;j<16;j++)q[p[j]]=j;
   bool x1=(a[0]==4&&a[1]==1&&b[0]==8&&b[1]==2&&p[3]==12&&p[12]!=3&&p[p[12]]==3);
   ++total; totalx+=x1;
   p46.check(p,q,x1);p19.check(p,q,x1);p7E.check(p,q,x1);
  }while(next_permutation(c.begin(),c.end()));
 }while(next_permutation(b.begin(),b.end()));}while(next_permutation(a.begin(),a.end()));
 assert(total==13063680 && totalx==5040);
 p46.show();p19.show();p7E.show();
}
