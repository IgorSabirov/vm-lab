#include <bits/stdc++.h>
using namespace std;
using u=unsigned long long;
const string C="0123456789ABCDEF";
int aa[16],bb[16],f[16],r[16];
int step(int*a,int n,int s,int&J){
 int b[1024],m=0;
 if(s<0){for(int i=0;i<n;i++)b[i]=r[a[i]];
 for(int i=0;i<n;i++)a[i]=(b[i]&10)|(b[i?i-1:n-1]&5);}
 J=0;
 for(int i=0;i<n;i++){
 int x=a[i],y=a[i+1==n?0:i+1],z=a[i?i-1:n-1];
 J+=((x&5)&&(x&10)&&x!=12)||(x==8&&y==4);
 if(x==3)b[m++]=1,b[m++]=2;
 else if(x==12)b[m++]=8,b[m++]=4;
 else if(x==1&&y==2)b[m++]=3;
 else if(x==8&&y==4)b[m++]=12;
 else if(!((x==2&&z==1)||(x==4&&z==8)))b[m++]=x;
 }
 assert(m<1000);
 if(s>0)for(int i=0;i<m;i++)a[i]=f[(b[i]&10)|(b[i+1==m?0:i+1]&5)];
 else copy(b,b+m,a);
 return m;
}
u trace(const string&w,int s,int T,int&last){
 int a[1024],n=w.size(),J,p=0,q=0;
 for(int i=0;i<n;i++)a[i]=C.find(w[i]),p+=!!(a[i]&5),q+=!!(a[i]&10);
 if(!p||!q)return 0;
 u h=n*128+p*10+q;
 for(int t=0;t<T;t++){
 n=step(a,n,s,J);h=h*1000003+n*32+J;
 }
 last=n;return h;
}
int main(int ar,char**av){
 for(int x=0;x<16;x++){int y=x/4+4*(x%4),h=(x&5)&&(x&10);
 f[x]=y^(h?(x&12):0);r[x]=y^(h?(x&3):0);}
 int base=atoi(av[1]),nmax=atoi(av[2]);
 for(int l=1;l<=nmax;l++){
 unordered_map<u,vector<string>> L;int cnt=0,al=0;
 int p=base/10,q=base%10;
 int M=1;for(int i=0;i<p+q;i++)M*=3;
 for(int ma=1;ma<(1<<l);ma+=2)if(__builtin_popcount(ma)==p)
 for(int mb=1;mb<(1<<l);mb++)if(__builtin_popcount(mb)==q)
 for(int j=0;j<M;j++){
 string w;int y=j;
 for(int i=0;i<l;i++){
 int a=0,b=0;
 if((ma>>i)&1){a=(int[]){1,4,5}[y%3];y/=3;}
 if((mb>>i)&1){b=(int[]){2,8,10}[y%3];y/=3;}
 w+=C[a+b];
 }
 bool ok=1;for(int i=1;i<l;i++)if((ma>>i&1)&&w.substr(i)+w.substr(0,i)<w){ok=0;break;}
 if(!ok)continue;
 int n;u k=trace(w,1,48,n);if(!k||n<=l)continue;L[k].push_back(w);cnt++;
 }
 for(auto&[k,V]:L)if(V.size()>1){
 int n,m;map<u,vector<pair<int,string>>> W;
 for(auto&w:V){u z=trace(w,1,256,n);trace(w,-1,256,m);W[z].emplace_back(m,w);}
 for(auto&[z,R]:W)if(R.size()>1){
 sort(R.begin(),R.end());int t;trace(R[0].second,1,256,t);
 if(R.front().first<t&&R.back().first>t){
 cout<<t;for(auto&[v,w]:R)cout<<" "<<w<<" "<<v;cout<<endl;al++;
 }
 }}
 cerr<<l<<" "<<cnt<<" "<<al<<endl;
 }
}
