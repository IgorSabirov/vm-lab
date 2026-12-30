// For each law, intersect time sets across all starts. An eliminated time
// cannot be restored by later starts. No assumption about its response at 23.
#define REUSE_RING
#include "rulecontrol/control.cpp"
constexpr int N=700;
int main(){
 P p{0,1,2,3};vector<P> all;
 do{all.push_back(p);}while(next_permutation(p.begin()+1,p.end()));
 cout<<"free_A,free_B,hit_A,hit_B,sign,surviving_times_abs,starts_used,max_steps\n";
 for(P sa:all)for(P sb:all)for(P ca:all)for(P cb:all){
   if(sa==ca && sb==cb)continue;
   int fw[16],bw[16];
   for(int v=0;v<16;v++){
     int a=A(v),b=B(v);
     fw[v]=m((b?ca:sa)[a],(a?cb:sb)[b]);bw[fw[v]]=v;
   }
   for(int sign:{-1,1}){
     array<int,N+1> ok;ok.fill(1); int top=N,used=0;
     for(int ix:{6,9,7,11,13,14,15})for(int iy:{9,6,11,7,14,13,15}){
       if(!top)continue;
       Ring w=init(ix,iy),z; P target=read4(w);
       for(int j=0;j<4;j++)target[j]=(j<2?ca:cb)[target[j]];
       used++;
       for(int t=1;t<=top;t++){
         if(sign==-1){
            for(Cell &q:w)q.s=bw[q.s];
            transport(w,z,-1);inter(z,w);
         }else{
            inter(w,z);transport(z,w,1);
            for(Cell &q:w)q.s=fw[q.s];
         }
         if(ok[t]&&read4(w)!=target)ok[t]=0;
       }
       while(top&&!ok[top])top--;
     }
     cout<<text(sa)<<','<<text(sb)<<','<<text(ca)<<','<<text(cb)<<','<<sign<<',';
     for(int t=1;t<=top;t++)if(ok[t])cout<<t<<(t<top?" ":"");
     cout<<','<<used<<','<<N<<'\n';
   }
 }
}
