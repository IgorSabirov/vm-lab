// Scan for closed return to one of two input sites. No target value specified.
// Direct simulation of the full torus, no minimum-image cutoff.
#include <cstdint>
#include <array>
#include <iostream>
#include <algorithm>
#include <vector>
#include <string>
#include <cassert>
#include <fstream>
using namespace std;
using U=uint64_t;
struct Z{U p,x;int at(int i)const{return ((p>>i)&1)+2*((x>>i)&1);}
 void put(int i,int c){U h=1ull<<i;p=(p&~h)|((c&1)?h:0);x=(x&~h)|((c&2)?h:0);}
};
using Four=array<Z,4>;
int L,m,n;
U firstCol,lastCol,all;
void init(int l){L=l;n=L*L;firstCol=0;all=~0ull>>(64-n);for(int i=0;i<l;i++) firstCol|=1ull<<(i*l);lastCol=firstCol<<(l-1);}
inline U up(U x){return (x>>L)|((x<<(n-L))&all);}
inline U dn(U x){return ((x<<L)&all)|(x>>(n-L));}
inline U step(Z&z){
 U x=z.x,a=up(x),b=dn(x),c=((x&~firstCol)>>1)|((x&firstCol)<<(L-1)),d=((x&~lastCol)<<1)|((x&lastCol)>>(L-1));
 U w=c|d,lo=a^b^c^d,hi=(a&b)^(c&d)^((a^b)&(c^d));
 U f=(m==1?(lo&~hi):(lo^hi))&~(up(w)|dn(w));
 z.x=z.p^f;z.p=x;return f;
}
constexpr int H=10,K=6;
bool sym(int w){return w==6||w==9;}
int main(int argc,char**argv){
 assert(argc==6);string d=argv[1];int side=stoi(argv[2]),W=stoi(argv[3]),Ht=stoi(argv[4]),size=W*Ht,limit=1; for(int j=2;j<size;++j)limit*=3;assert(W<=side&&Ht<=side&&side<=8);
 int density=stoi(argv[5]); assert(density>=2&&size<=16);
 ofstream summary(d+"/input_search.csv"),out(d+"/input_hits.csv");
 summary<<"L,mode,contexts,N_events,action,full_same_or_ref,common_target,other_input_target,pure_action,strict_full,strict_two_bits,strict_other_target\n";
 out<<"L,mode,grid,r,q,M,t,delay,med,command,final,constant,distinct_bits,exact,weight\n";
 for(int l=side;l<=side;l++)for(m=1;m<=2;m++){
  init(l);long long A[9]={};long long tested=0;
  for(int R=0;R<size;R++)for(int Q=0;Q<size;Q++)if(R!=Q){
    int orbit=0;int gcount=(Ht==W?8:4);
    auto translate=[&](int i,int h){
      int x=i%W,y=i/W;
      if(h&1)x=W-1-x;
      if(h&2)y=Ht-1-y;
      if(h&4)swap(x,y);
      return y*W+x;
    };
    bool ok=true;
    for(int j=0;j<gcount;j++){
      int a=translate(R,j),b=translate(Q,j);
      if(a*size+b<R*size+Q)ok=false;
      if(a==R&&b==Q)orbit++;
    }
    if(!ok)continue;
    int weight=gcount/orbit;
    int r=R/W*l+R%W,q=Q/W*l+Q%W;
    vector<int> codes;
    auto visit=[&](auto&& visit,int k,int count,int raw)->void{
     if(k==0){codes.push_back(raw);return;}
     visit(visit,k-1,count,raw*3);
     if(count<density-2){visit(visit,k-1,count+1,raw*3+1);visit(visit,k-1,count+1,raw*3+2);}
    };
    visit(visit,size-2,0,0);
    for(int code:codes){
      Z base{0,0};int g=code;int cnt=0;
      string grid(size,'0');
      for(int i=0;i<size;i++)if(i!=R&&i!=Q){cnt+=!!(g%3);grid[i]+=g%3;base.put(i/W*l+i%W,g%3);g/=3;}
      if(cnt>density-2)continue;tested+=weight;grid[R]='u';grid[Q]='v';
      Four a;for(int j=0;j<4;j++){a[j]=base;a[j].put(r,1+j/2);a[j].put(q,1+j%2);}
      Four states[H+K+1];int cmd[H+K+1]={};states[0]=a;
      for(int t=1;t<=H+K;t++){
        for(int j=0;j<4;j++)cmd[t]|=((step(a[j])>>r)&1)<<j;
        states[t]=a;
      }
      for(int t=1;t<=H;t++){
       U z[4];for(int j=0;j<4;j++)z[j]=states[t][j].p&states[t][j].x;
       U mask=(z[0]^z[1])&~((z[0]^z[3])|(z[1]^z[2]))&~((1ull<<r)|(1ull<<q));
       while(mask){
        int w=__builtin_ctzll(mask);mask&=mask-1;A[0]+=weight;
        for(int k=1;k<=K;k++){
         int e=t+k;if(!sym(cmd[e]))continue;
         A[1]+=weight;
         auto& last=states[e];int u=last[0].at(r),v=last[1].at(r);
         if(last[2].at(r)!=u||last[3].at(r)!=v)continue;
         A[2]+=weight;A[3+(u!=v)]+=weight;
         int reference=-1;bool exact=true,cmdok=true;
         for(int j=0;j<4&&cmdok;j++){
           int natural=states[t][j].at(w);
           for(int c=0;c<4;c++){
            Z h=states[t][j];h.put(w,c);U f=0;
            for(int stepn=0;stepn<k;stepn++)f=step(h);
            int p=((f>>r)&1)^(c==3);
            if(reference==-1)reference=p;
            if(p!=reference){cmdok=false;break;}
            if((h.at(r)==last[j].at(r))!=((c==3)==(natural==3)))exact=false;
           }
         }
         if(!cmdok)continue;
         A[5]+=weight;
         string med,final,ops;
         for(int j=0;j<4;j++){
          med+='0'+states[t][j].at(w);final+='0'+last[j].at(r);ops+='0'+((cmd[e]>>j)&1);
         }
         bool both=med.find('1')!=string::npos&&med.find('2')!=string::npos;
         if(exact){A[6]+=weight;A[7]+=both*weight;A[8]+=(u!=v)*weight;}
         out<<l<<","<<m<<","<<grid<<","<<r<<","<<q<<","<<w<<","<<t<<","<<k<<","<<med<<","<<ops<<","<<final<<","<<(u==v)<<","<<both<<","<<exact<<","<<weight<<"\n";
        }
       }
      }
    }
  }
  summary<<l<<","<<m<<","<<tested;for(auto a:A)summary<<","<<a;summary<<endl;
 }
}
