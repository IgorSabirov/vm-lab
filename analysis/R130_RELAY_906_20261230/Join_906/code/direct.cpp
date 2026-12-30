#include "word.hpp"
// Exhaustive test with two carriers. N is the ring length. h is (index_B-index_A) mod N.
// A positive gap is the first counterexample, grouped by port, g and two observations.
struct State {int n,h,a,b;};
bool event(const State&k,int s){
 auto [n,h,a,b]=k;
 if(h==0)return a!=b||a!=(s>0?2:1);
 return s>0 ? (h==n-1&&a==2&&b==2) : (h==1&&a==1&&b==1);
}
void advance(State&k,const L&t,int s){
 auto &[n,h,a,b]=k;
 if(a==b&&a!=3){
   if(!h){n++;h=a==1?1:n-1;}
   else if(h==(a==1?1:n-1)){--n;h=0;}
 }
 if(s>0 && ++h==n)h=0;
 if(!h){int m=t[v(a,b)];a=A(m);b=B(m);}
 else {a=A(t[v(a,0)]);b=B(t[v(0,b)]);}
 if(s<0){if(h==0)h=n;h--;}
}
vector<State> probes[2];
int check(const L&t,int s,bool full,int ka=1,int kb=1){
 int val[4][2][4]={},fail=4;
 for(auto k:probes[s>0]){
   int a=k.a,b=k.b;
   for(int g=1;g<fail;g++){
     advance(k,t,s);
     if(event(k,s)){
       int &i=val[g][0][2*(a!=ka)+(k.a!=ka)],&j=val[g][1][2*(b!=kb)+(k.b!=kb)];
       if((i&&i!=a)||(j&&j!=b)){if(!full||g==1)return g;fail=g;}
       i=a;j=b;break;
     }
   }
 }
 return fail;
}
bool transfer(const L&p,int own,int bit){
 for(int x=0;x<16;x++)if(((x>>(own+2*bit))&1)!=((p[x]>>(own+2*(1-bit)))&1))return false;
 return true;
}
int main(int argc,char**argv){
 assert(argc==2);string dir=string(argv[1])+"/";
 ofstream z(dir+"direct.csv");z<<"code,free,transfer,clock\n";
 ifstream f(dir+"relax.csv");string x;getline(f,x);map<string,pair<int,int>> chk;
 while(getline(f,x)){
   vector<string> fields;istringstream is(x);string u;while(getline(is,u,','))fields.push_back(u);
   chk[fields[0]]={stoi(fields[2]),stoi(fields[10])};
 }
 ifstream ff(dir+"candidates.csv");getline(ff,x);set<string> cl;
 while(getline(ff,x))cl.insert(x.substr(16,16));
 assert(cl.size()==144&&chk.size()==1473);
 for(int s:{1,-1})for(int n=1;n<=4;n++)for(int a=1;a<=3;a++)for(int b=1;b<=3;b++)for(int h=0;h<n;h++){
    State k{n,h,a,b};if(event(k,s))probes[s>0].push_back(k);
 }
 long long tot=0,plus=0,minus=0,both=0,freeok=0,transferok=0,flex=0,clk=0;
 long long parts[4][4][3]={};set<string> uncon,untr,anyE;
 ofstream sen(dir+"sensors.csv");sen<<"A,B,clock,free,transfer\n";
 rules([&](const L&p){
   tot++;
   bool tr=(transfer(p,0,0)||transfer(p,0,1))&&(transfer(p,1,0)||transfer(p,1,1));
   bool free=A(p[1])!=1&&B(p[2])!=1;
   int h=check(p,1,tr),j=check(inv(p),-1,tr);
   plus+=h==4;minus+=j==4;
   if(tr){
     flex++;auto r=chk.at(code(p));assert(r.first==h%4&&r.second==j%4);
   }
   for(int ka=1;ka<=3;ka++)for(int kb=1;kb<=3;kb++){
     if(check(p,1,false,ka,kb)!=4 || check(inv(p),-1,false,ka,kb)!=4)continue;
     auto &a=parts[ka][kb];a[0]++;anyE.insert(code(p));
     if(A(p[v(ka,0)])!=ka && B(p[v(0,kb)])!=kb){a[1]++;uncon.insert(code(p));}
     if(tr){a[2]++;untr.insert(code(p));}
   }
   if(h==4&&j==4){
      both++;freeok+=free;transferok+=tr;bool clock=cl.count(code(p));clk+=clock;
      z<<code(p)<<","<<free<<","<<tr<<","<<clock<<"\n";
   }
 });
 for(int i=1;i<=3;i++)for(int j=1;j<=3;j++){auto &a=parts[i][j];sen<<i<<","<<j<<","<<a[0]<<","<<a[1]<<","<<a[2]<<"\n";}
 cout<<"any partition E "<<anyE.size()<<" free "<<uncon.size()<<" transfer "<<untr.size()<<endl;
 cout<<tot<<" "<<plus<<" "<<minus<<" "<<both<<" free "<<freeok<<" tr "<<transferok<<" flex "<<flex<<" clk "<<clk<<"\n";
 assert(tot==13063680 && flex==1473 && transferok==1 && untr.size()==1 && uncon.size()==4);
}
