// Independent update on bonds, in coordinates where the ray always goes forward.
// Read only the common input, compare to complete named data after each update.
#include <bits/stdc++.h>
using namespace std;
using B=unsigned char;
using W=basic_string<B>;
using U=unsigned long long;
const char *digits="0123456789abcdef";
B J(int v){return (v&1)*8+(v&2)*2+(v&4)/2+(v&8)/8;}
bool merge(B a,B b){return (a==1&&b==2)||(a==8&&b==4);}
W flip_start(const W& w){ // J I at the shared cut
 W r;int n=w.size(),k=merge(w.back(),w[0]);
 for(int j=k;j<n+k;){
   int u=w[j%n],v=w[(j+1)%n];
   if(merge(u,v)){r.push_back(J(u+v));j+=2;continue;}
   if(u==3){r.push_back(8);r.push_back(4);}
   else if(u==12){r.push_back(1);r.push_back(2);}
   else r.push_back(J(u));
   j++;
 }return r;
}
W edge(const W& w){
 // For each original edge that survives, the new bit column depends
 // on upstream and downstream endpoints. Insert new internal bonds directly.
 int n=w.size();W y;y.reserve(n+16);
 int k=merge(w[n-1],w[0]);
 for(int j=k;j<n+k;j++){
   B p=w[(j+n-1)%n],s=w[j%n],t=w[(j+1)%n],q=w[(j+2)%n];
   if(s==3)y.push_back(0);
   if(s==12)y.push_back(12);
   if(merge(s,t))continue;
   B b=s==12?0:((p==8&&s==4)?8:s&10);
   B a=t==12?0:((t==8&&q==4)?4:t&5);
   y.push_back(a+b);
 }return y;
}
struct K{int a=0,b=0,d=0;}; // free b1/a1, free b2/a2 and all B/A inversions
K invs(const W& w){
 auto k=w.find((B)12);assert(k!=W::npos);
 K z;int r=0,s=0,all=0;
 for(size_t j=0;j<w.size();j++){
   int v=w[(j+k)%w.size()],a=v&5,b=v&10;
   if(v==12){r=s=all=0;continue;}
   r+=b==2;s+=b==8;all+=b!=0;
   if(a==1)z.a+=r;
   if(a==4)z.b+=s;
   if(a)z.d+=all;
 }return z;
}
struct Bits{int s=0,m=0,p=0,q=0;};
int main(int argc,char**argv){
 assert(argc==2);string root=string(argv[1])+"/";
 ifstream inputs(root+"cases"),ev(root+"events.csv"),frames(root+"frames.csv"),rr(root+"rays.csv");
 assert(inputs&&ev&&frames&&rr);
 ofstream table(root+"verdict.csv"),big(root+"large.csv");
 table<<"id,ray,L0,T,C1,C2,first_cert,sorted,cycle,first_H1,last_H1,first_H2,last_H2,last_S,last_M,both_H0,both_SM0,all_H1,all_H2,both_anytime,verdict,events,checked_frames\n";
 big<<"ray,t,n,S1,M1,S2,M2,H1,H2,C1,C2,K1_oriented,K2_oriented,all_inversions,cert\n";
 string row,id,rule,word;int T,flag;
 getline(frames,row);getline(ev,row);getline(rr,row);
 long long total=0,checks=0,events=0,nInv=0,ray_count=0;char label[1050];
 while(inputs>>id>>rule>>word>>T>>flag){
  W w;for(char c:word)w+=B(strchr(digits,c)-digits);
  assert(rule=="X"&&flag==1);
  for(int ray:{1,-1}){
   W x=ray==1?w:flip_start(w);
   int r,t,n,sp,mg,len,tags,cnt,peak,pool,restored;
   long long visits;
   assert(getline(rr,row));
   assert(sscanf(row.c_str(),"%1049[^,],%d,%d,%d,%d,%d,%d,%lld,%d,%d",label,&r,&t,&len,&tags,&cnt,&peak,&visits,&pool,&restored)==10);
   assert(id==label&&r==ray&&t==T&&len==(int)word.size()&&restored==1);
   vector<Bits> counts(T+1);
   for(int i=0;i<cnt;i++){
    int a,b,d,k,pos;assert(getline(ev,row));
    assert(sscanf(row.c_str(),"%1049[^,],%d,%d,%d,%d,%d,%d,%d",label,&r,&t,&a,&b,&d,&k,&pos)==8);
    assert(id==label&&r==ray&&t>=0&&t<=T&&a>=1&&b<=tags&&a<b);
    Bits& u=counts[t];
    if(k==3)u.s++;else if(k==-3)u.m++;else if(k==12)u.p++;else{assert(k==-12);u.q++;}
   }
   events+=cnt;
   int A=-1,B2=-1,cert=-1,sorted=-1,cycle=-1,first1=-1,last1=-1,first2=-1,last2=-1,ls=-1,lm=-1,both0=0,sm0=0,all1=1,all2=1,same=0;
   K prev;Bits last;
   int future1=-1,future2=-1;long long vcount=0;
   set<W> seen;
   for(t=0;t<=T;t++){
    assert(getline(frames,row));int h;U bh,nh;
    assert(sscanf(row.c_str(),"%1049[^,],%d,%d,%d,%d,%d,%llu,%llu",label,&r,&h,&n,&sp,&mg,&bh,&nh)==8);
    assert(id==label&&r==ray&&h==t&&n==(int)x.size());
    Bits e;U hash=0;int a=0,b=0,c=0,d=0;
    for(int j=0;j<n;j++){
       int u=x[j],v=x[j+1==n?0:j+1];
       hash=hash*65599ULL+(ray==1?u:J(u))+1;
       e.s+=(u==3); e.m+=(u==1&&v==2);e.p+=(u==12);e.q+=(u==8&&v==4);
       a+=(u&5)==1;b+=(u&10)==2;c+=(u&5)==4;d+=(u&10)==8;
    }
    int i=a*b,j=c*d;
    if(!t){A=i;B2=j;}else{assert(A==i&&B2==j&&e.m<=last.m&&e.p>=last.p);}
    assert((i||!(e.s+e.m))&&(j||!(e.p+e.q)));
    const auto &v=counts[t];Bits u=ray==1?e:Bits{e.p,e.q,e.s,e.m};
    assert(bh==hash&&sp==e.p+e.s&&mg==e.m+e.q&&v.s==u.s&&v.p==u.p&&v.m==u.m&&v.q==u.q);
    int ca=ray==1?A:B2,cb=ray==1?B2:A;
    int h1=u.s+u.m,h2=u.p+u.q;
    if(h1){if(first1<0)first1=t;last1=t;}else all1=0;
    if(h2){if(first2<0)first2=t;last2=t;}else all2=0;
    if(h1&&h2)same=1;
    if(sp)ls=t;if(mg)lm=t;
    if(!t){both0=h1*h2>0;sm0=sp*mg>0;}
    K z{-1,-1,-1};
    if(e.p){
      z=invs(x);
      if(t&&last.p){
        assert(z.a<=prev.a-last.s&&z.b<=prev.b-last.q&&z.d<=prev.d);
        if(prev.d==0)assert(e.m==last.m&&e.p==last.p&&z.d==0);
        nInv++;
      }
      if(!z.d&&sorted<0)sorted=t;
      if(!e.m&&cert<0)cert=t;
      if(cert>=0)assert(!e.m);
    }
    if(A&&B2&&!e.p&&cycle<0&&n<=80){
       W q=x;for(int f=1;f<n;f++)q=min(q,x.substr(f)+x.substr(0,f));
       if(!seen.insert(q).second)cycle=t;
    }
    if(id=="big")big<<ray<<','<<t<<','<<n<<','<<u.s<<','<<u.m<<','<<u.p<<','<<u.q<<','<<h1<<','<<h2<<','<<ca<<','<<cb<<','<<z.a<<','<<z.b<<','<<z.d<<','<<(cert>=0)<<'\n';
    if(e.p&&!e.m&&z.a==0&&future1<0)future1=t;
    if(e.p&&!e.m&&z.b==0&&future2<0)future2=t;
    if(future1>=0)assert(!e.s&&!e.m);
    if(future2>=0)assert(!e.q&&!e.m);
    checks++;vcount+=n;
    if(t<T){W y=edge(x);assert((int)y.size()==n+sp-mg);x.swap(y);}
    last=e;prev=z;
   }
   assert(vcount==visits);
   total+=vcount;ray_count++;
   string verdict=A&&B2?(cert>=0?"finite":sorted>=0?"coexist_sorted":cycle>=0?"coexist_cycle":"open"):"outside";
   if(cert>=0)assert(cycle<0);
   table<<id<<','<<ray<<','<<word.size()<<','<<T<<','<<(ray==1?A:B2)<<','<<(ray==1?B2:A)<<','<<cert<<','<<sorted<<','<<cycle<<','<<first1<<','<<last1<<','<<first2<<','<<last2<<','<<ls<<','<<lm<<','<<both0<<','<<sm0<<','<<all1<<','<<all2<<','<<same<<','<<verdict<<','<<cnt<<','<<T+1<<'\n';
  }
 }
 assert(!getline(rr,row)&&!getline(frames,row)&&!getline(ev,row));
 cout<<"rays="<<ray_count<<" frames="<<checks<<" events="<<events<<" vertices="<<total<<" checked_K_transitions="<<nInv<<" errors=0\n";
 return 0;
}
