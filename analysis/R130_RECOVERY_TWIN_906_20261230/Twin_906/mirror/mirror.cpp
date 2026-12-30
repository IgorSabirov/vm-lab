// Direct simulation of the original map and of its reflected conjugates.
// Coordinate algorithm adapted from Audit_906/coordinates.h. All comparisons exact.
#include <bits/stdc++.h>
#include <omp.h>
using namespace std;
constexpr int H=160, F=10;
struct Obs{
 int q=0,Y[2]={},E=0,T=0,D=0;
 bool match(const Obs &b,bool sw)const{
  if(D!=b.D||Y[0]!=b.Y[sw]||Y[1]!=b.Y[!sw])return false;
  if(!sw)return q==b.q&&E==b.E&&T==b.T;
  if(q!=((b.q&1)*2+(b.q>>1)))return false;
  for(int i=0;i<3;++i)for(int j=0;j<3;++j){
    int a=3*i+j,c=3*j+i;
    if(((E>>a)^(b.E>>c))&1)return false;
    if(((T>>a)^(b.T>>c))&1)return false;
  }
  return true;
 }
 uint32_t pack()const{return (D+3)|(q<<3)|(Y[0]<<5)|(Y[1]<<8)|(E<<11);}
};
struct State{
 int n,x[6],c[6];
 string word()const{
  string w(n,0);
  for(int j=0;j<6;++j)w[x[j]]|=((c[j]&1)+2*(c[j]&2))<<(j>=3);
  for(auto &h:w)h="0123456789ABCDEF"[(int)h];
  return w;
 }
 State convert(bool rev,bool sw)const{
  State a=*this;
  for(int j=0;j<6;++j){
   int k=sw?(j+3)%6:j;
   a.c[k]=c[j];a.x[k]=rev?(n-x[j])%n:x[j];
  }
  return a;
 }
 template<bool rev,bool sw>bool equiv(const State&a)const{
  if(n!=a.n)return false;
  int r=(sw?a.x[3]:a.x[0])+(rev?x[0]:-x[0]);
  for(int j=0;j<6;++j){
   int k=sw?(j+3)%6:j;
   int d=a.x[k]+(rev?x[j]:-x[j])-r;
   if(c[j]!=a.c[k]||(d!=0&&d!=n&&d!=-n))return false;
  }return true;
 }
 void L(int s){
  for(int j=0;j<6;++j){int i=j<3?3:0;
   if(x[j]==x[i]||x[j]==x[i+1]||x[j]==x[i+2])
     c[j]=1+(c[j]+s+2)%3;
   else if(c[j]!=3)c[j]=3-c[j];
  }
 }
 template<bool rev,bool sw>void Q(int s){
  for(int j=sw?3:0;j<(sw?6:3);j++){
   x[j]+=rev?s:-s;
   if(x[j]<0)x[j]+=n;if(x[j]>=n)x[j]-=n;
  }
 }
 template<bool rev,bool sw>Obs step(int s){
  // R reverses the spatial order. P exchanges ports. J=RP. Time sign is independent.
  if(s<0){L(-1);Q<rev,sw>(-1);}
  int shift[6]={},split[3],join[3],ns=0,nm=0;
  int alone=63;Obs o;
  constexpr int first=rev==sw?1:2;
  for(int i=0;i<3;++i)for(int j=3;j<6;++j)if(x[i]==x[j]){
   int a=c[i],b=c[j],bit=1<<(3*i+j-3);
   alone&=~((1<<i)|(1<<j));
   o.T|=bit;
   if(a==1&&b==3)o.q|=1;
   if(a==3&&b==1)o.q|=2;
   if((a&2)&&(b&1))o.Y[0]|=1<<i;
   if((a&1)&&(b&2))o.Y[1]|=1<<(j-3);
   if(!(a==b&&a==(s>0?2:1)))o.E|=bit;
   if(a==b&&a<3){split[ns++]=x[i];++shift[a==first?j:i];}
  }
  for(int i=0;i<3;++i)if((alone>>i&1)&&c[i]!=3)
   for(int j=3;j<6;++j)if((alone>>j&1)&&c[i]==c[j]){
    int u=c[i]==first?i:j,v=c[i]==first?j:i;
    if((x[u]+1==x[v])||(x[u]==n-1&&!x[v])){
     join[nm++]=x[v];
     if(c[i]==(s>0?2:1))o.E|=1<<(3*i+j-3);
    }
   }
  int d=ns-nm;
  if(ns||nm){
   for(int k=0;k<6;k++){
    for(int m=0;m<ns;m++)shift[k]+=x[k]>split[m];
    for(int m=0;m<nm;m++)shift[k]-=x[k]>=join[m];
    x[k]+=shift[k];
    if(x[k]<0)x[k]+=n+d;
   }
   n+=d;
  }
  if(s>0){Q<rev,sw>(1);L(1);}
  o.D=s*d;
  return o;
 }
};
struct Rec{
 State origin;
 int per,roots;
 uint32_t bits[2*H];
};
vector<Rec> v;
template<bool rev,bool sw>Obs verify(const State&a,const Obs &o,State&b,int s){
 Obs r=b.step<rev,sw>(s);assert((a.equiv<rev,sw>(b)));assert(o.match(r,sw));return r;
}
int main(){
 vector<State> seeds;
 for(int n=3;n<=9;++n)for(int u=1;u<n;++u)for(int w=u+1;w<n;++w)
 for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)for(int k=j+1;k<n;k++)
 for(int f=0;f<729;f++){
  State a{n,{0,u,w,i,j,k},{}};int t=f;
  for(auto&c:a.c){c=t%3+1;t/=3;}
  string z=a.word();
  if(z<=z.substr(u)+z.substr(0,u)&&z<=z.substr(w)+z.substr(0,w))seeds.push_back(a);
 }
 assert(seeds.size()==1051254);
 v.resize(seeds.size()); vector<Rec> reflected(seeds.size());
 long long aux=0,nJ=0,opposite=0,both=0;
 #pragma omp parallel for schedule(dynamic,1024) reduction(+:aux,nJ,opposite,both)
 for(int i=0;i<(int)seeds.size();++i){
  auto& r=v[i];State seed=r.origin=seeds[i];
  r.per=0;
  auto w=seed.word();int u=seed.x[1];
  r.roots=w==w.substr(u)+w.substr(0,u)?1:3;
  State J=seed.convert(1,1);
  auto& m=reflected[i];m.origin=J;m.per=0;m.roots=r.roots;
  for(int s:{1,-1}){
   State a=seed,b=J,space=seed.convert(1,0),port=seed.convert(0,1),plain=J;
   for(int h=0;h<H;h++){
    Obs o=a.step<0,0>(s);
    r.bits[2*h+(s<0)]=o.pack();
    if(s==1&&!r.per&&a.equiv<0,0>(seed))r.per=h+1;
    if(s==-1&&r.per==h+1)assert((a.equiv<0,0>(seed)));
    Obs raw=verify<1,1>(a,o,b,s); m.bits[2*h+(s<0)]=raw.pack();
    if(s==1&&!m.per&&b.equiv<0,0>(J))m.per=h+1;
    if(s==-1&&m.per==h+1)assert((b.equiv<0,0>(J)));
    assert(m.per==r.per);
    ++nJ;opposite+=(o.q==1||o.q==2);both+=o.q==3;
    if(h==0||i%257==0){
      verify<1,0>(a,o,space,s);
      verify<0,1>(a,o,port,s);
      {Obs r0=plain.step<0,0>(s);assert((a.equiv<1,1>(plain)));assert(o.match(r0,true));} // J input, old Q; must equal the reflected map up to rotation
      ++aux;
    }
   }
  }
 }
 ofstream out("conjugacy.csv");
 out<<"map,starts,signed_steps,q13_ne_q31,both_q,errors\n";
 out<<"J_reflected_Q,"<<v.size()<<","<<nJ<<","<<opposite<<","<<both<<",0\n";
 for(string key:{"R","P","J_original_Q"})out<<key<<','<<v.size()<<','<<aux<<",,,0\n";
 out.close();
 cerr<<"All direct conjugacy checks passed. "<<nJ<<" steps.\n";
 ofstream cache("cache.bin",ios::binary);
 cache.write((char*)v.data(),v.size()*sizeof(Rec));
 assert(cache);cache.close();
 ofstream image("reflected.bin",ios::binary);
 image.write((char*)reflected.data(),reflected.size()*sizeof(Rec));
 assert(image);image.close();return 0;
}
