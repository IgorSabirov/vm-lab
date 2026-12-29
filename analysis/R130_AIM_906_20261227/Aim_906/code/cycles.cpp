// All 4^9 states, all perturbations of one site, all possible local setpoints.
// By torus translation a prospective receiver can always be put at the origin.
#include <iostream>
#include <string>
#include <algorithm>
#include <fstream>
#include <cassert>
#include <map>
#include <array>
#include <vector>
using namespace std;
constexpr int n=9,L=3,B=1<<n,N=B*B,H=12;
int nx[N],pr[N],per[N],steady[N],f[B],ax[n],di[n],jump[H+1][N];
int val(int z,int i=0){return ((z>>(i+n))&1)+2*((z>>i)&1);}
int put(int z,int i,int c){return (z&~((B+1)<<i))|((((c&1)<<n)|(c>>1))<<i);}
int swapz(int z){return ((z&(B-1))<<n)|(z>>n);}
string grid(int z){
 string w;for(int i=0;i<9;i++)w+='0'+val(z,i);return w;
}
int main(int argc,char**argv){
 assert(argc==2);
 ofstream summary(string(argv[1])+"/census.csv"),phases(string(argv[1])+"/phases.csv"),witness(string(argv[1])+"/loops.csv");
 summary<<"mode,sign,states,orbits,max_period,steady0,steady3,orbits_steady0,orbits_steady3,equalized_backgrounds,active_backgrounds,strict_backgrounds,strict_anchor_backgrounds,all_phase_loops\n";
 phases<<"mode,sign,T,common,variable_action,clamp_sensitive,pure_N,steady_reference,first_correction\n";
 witness<<"mode,sign,grid,receiver_color,period,constant_on_orbit,tM,T,site,reference_steady_steps,med_colors,actions\n";
 for(int i=0;i<n;i++)for(int a=-1;a<=1;a++)for(int b=-1;b<=1;b++)if(a||b)
   (a*b?di[i]:ax[i])|=1<<((i%3+3+a)%3+3*((i/3+3+b)%3));
 for(int m:{1,2}){
  for(int v=0;v<B;v++){
   f[v]=0;
   for(int i=0;i<n;i++)if(!(di[i]&v)&&__builtin_popcount(v&ax[i])>=1&&__builtin_popcount(v&ax[i])<=m)f[v]|=1<<i;
  }
  for(int z=0;z<N;z++){
   int p=z>>9,x=z%512;
   nx[z]=(x<<9)|(p^f[x]);pr[z]=((x^f[p])<<9)|p;per[z]=0;
  }
  int no=0,mp=0;int cs[4]={},co[4]={};
  for(int z=0;z<N;z++){
   assert(nx[pr[z]]==z && pr[nx[z]]==z && swapz(nx[z])==pr[swapz(z)]);
   if(per[z])continue;
   no++;int i=z,l=0;bool ok=true;
   do{ok&=val(i)==val(z);i=nx[i];l++;}while(i!=z);
   mp=max(mp,l);if(ok){cs[val(z)]+=l;co[val(z)]++;}
   do{per[i]=l;steady[i]=ok;i=nx[i];}while(i!=z);
  }
  for(int s:{1,-1}){
   for(int z=0;z<N;z++){
     jump[0][z]=z;for(int j=1;j<=H;j++)jump[j][z]=(s>0?nx:pr)[jump[j-1][z]];
   }
   int stats[H+1][6]={};int q[4]={};vector<bool> valid(N,false);
   for(int b=0;b<N;b++)if(val(b)==0){
    int A[H+1][4],C[H+1][4];bool flags[4]={};bool first=false;
    for(int d=0;d<4;d++)for(int j=0;j<=H;j++){
      A[j][d]=jump[j][put(b,0,d)];C[j][d]=val(A[j][d]);
    }
    for(int t=1;t<=H;t++){
     int g=C[t][0];if(C[t][1]!=g||C[t][2]!=g||C[t][3]!=g)continue;
     stats[t][0]++;flags[0]=true;
     string cmd;for(int d=0;d<4;d++)cmd+='0'+(f[s==1?A[t-1][d]%512:A[t-1][d]>>9]&1);
     if(cmd=="0000"||cmd=="1111")continue;
     flags[1]=true;stats[t][1]++;
     int ref=put(b,0,g);bool loose=false,pure=false;
     for(int a=1;a<t;a++)for(int k=1;k<n;k++){
       string seq;int bits=0;
       for(int r=0;r<4;r++){int h=val(A[a][r],k);seq+='0'+h;bits|=(h==3)<<r;}
       if(bits==0||bits==15)continue;
       bool all=true,exact=true;
       for(int h=0;h<4;h++){
        bool bad=false;
        for(int r=0;r<4;r++){
         int alt=jump[t-a][put(A[a][r],k,h)];
         bool loss=val(alt)!=g;
         bad|=loss;
         exact&=(loss==((h==3)!=(seq[r]=='3')));
        }
        all&=bad;
       }
       loose|=all;
       if(exact){
         assert(all);pure=true;
         int hold=0;for(;t+hold<=H&&C[t+hold][0]==g&&C[t+hold][1]==g&&C[t+hold][2]==g&&C[t+hold][3]==g;hold++);
         witness<<m<<","<<s<<","<<grid(ref)<<","<<g<<","<<per[ref]<<","<<steady[ref]<<","<<a<<","<<t<<","<<k<<","<<hold<<","<<seq<<","<<cmd<<"\n";
       }
     }
     stats[t][2]+=loose;stats[t][3]+=pure;
     if(pure){flags[2]=true;stats[t][5]+=!first;first=true;}
     if(pure&&steady[ref]){stats[t][4]++;flags[3]=true;valid[ref]=true;}
    }
    for(int l=0;l<4;l++)q[l]+=flags[l];
   }
   int fixed=0;for(int z=0;z<N;z++)if(valid[z]){
     int y=z;bool ok=true;do{ok&=valid[y];y=nx[y];}while(y!=z);
     fixed+=ok;
   }
   summary<<m<<","<<s<<","<<N<<","<<no<<","<<mp<<","<<cs[0]<<","<<cs[3]<<","<<co[0]<<","<<co[3];
   for(int l:q)summary<<","<<l;
   summary<<","<<fixed<<"\n";
   for(int i=1;i<=H;i++){phases<<m<<","<<s<<","<<i;for(int a:stats[i])phases<<","<<a;phases<<"\n";}
  }
 }
}
