#define main base_main
#include "classes.cpp"
#undef main
U encodebits(X x){return x.a|(x.b<<n)|(x.c<<(2*n))|(x.d<<(3*n));}
X unrank(U f){return {f&M,(f>>n)&M,(f>>(2*n))&M,(f>>(3*n))&M};}
U full(X x,U b){return encodebits(x)|(b<<(4*n));}
struct Info{
 U count=0,phases=0,unbroken=0,sameB=0,incB=0,neverB=0,fromAny=0,allVisible=0,regSameOrbit=0,everSameOrbit=0;
 void add(int d,int trace,int eq,int inc,int returned,int proj){
    count++;phases+=d;unbroken+=(trace==d);sameB+=(eq==d);incB+=(inc==d);neverB+=(eq==0);
    fromAny+=(eq>0);allVisible+=(proj==d);regSameOrbit+=(returned==d);everSameOrbit+=(returned>0);
 }
 void print(ostream&os)const{
   os<<count<<','<<phases<<','<<unbroken<<','<<sameB<<','<<incB<<','<<neverB<<','<<fromAny<<','<<allVisible<<','<<regSameOrbit<<','<<everSameOrbit<<'\n';
 }
};
int main(int argc,char**argv){
 if(argc!=2)return 2;
 string dir=argv[1];
 ofstream stats(dir+"/cycles.csv");
 stats<<"n,population,group,cycles,phases,trace_all,equal_all,include_all,equal_never,equal_some,projected_mask_all,same_cycle_all,same_cycle_some\n";
 for(n=3;n<=5;n++){
    M=(1u<<n)-1;
    U nx=1u<<(4*n),ns=1u<<(5*n);
    vector<unsigned char> state(ns);
    vector<U> path;
    vector<int> ans(nx,-1),projMask(1<<(4*n),-3);
    ofstream o(dir+"/orbits_"+to_string(n)+".csv");
    o<<"n,key,mask,period,reachable,essential,local_union,trace,equal,include,same_cycle,same_via_projection\n";
    for(U i=0;i<nx;i++){
       X x=unrank(i);End z=evolve(x);ans[i]=z.reg;
       int j=encode(project(x));int&v=projMask[j];if(v==-3)v=z.reg;else if(v!=int(z.reg))v=-2;
    }
    Info counted[2][4]{};
    for(U i=0;i<ns;i++){
       if(state[i])continue;
       path.clear();
       U ix=i;
       while(state[ix]==0){
          state[ix]=1;path.push_back(ix);
          X x=unrank(ix);U b=(ix>>(4*n))|x.need();
          ix=full(x.step(b),b);
       }
       if(state[ix]==1){
         const auto iter=find(path.begin(),path.end(),ix);assert(iter!=path.end());
         U key=*min_element(iter,path.end());U B=key>>(4*n);U ess=0,loc=0;
         int d=int(path.end()-iter),eq=0,inc=0,trace=0,samecycle=0,proj=0;
         for(auto it=iter;it!=path.end();++it){
            U node=*it;X x=unrank(node);U v=encodebits(x);assert((node>>(4*n))==B);
            ess|=B&(x.a^x.b);loc|=x.need();
            U final=ans[v];eq+=final==B;inc+=((final&B)==B);
            proj+=projMask[encode(project(x))]==int(B);
            U r=0;bool cont=true;
            for(int t=0;t<d;t++){
                r|=x.need();
                X y=x.step(B);
                if(!(x.step(r)==y)){cont=false;break;}
                x=y;
            }
            trace+=cont;
            if(final==B){
                X start=evolve(unrank(node)).start;
                samecycle+=state[full(start,B)]==1&&find(iter,path.end(),full(start,B))!=path.end();
            }
         }
         assert((trace==d)==(d==1||ess==0));
         int type=d==1?0:!B?1:!ess?2:3;
         bool reachable=i<nx;
         counted[0][type].add(d,trace,eq,inc,samecycle,proj);
         if(reachable)counted[1][type].add(d,trace,eq,inc,samecycle,proj);
         o<<n<<','<<key<<','<<B<<','<<d<<','<<reachable<<','<<ess<<','<<loc<<','<<trace<<','<<eq<<','<<inc<<','<<samecycle<<','<<proj<<'\n';
       }
       for(U j:path)state[j]=2;
    }
    for(int u=0;u<2;u++)for(int k=0;k<4;k++){
      stats<<n<<','<<(u?"reachable":"all")<<','<<array<string,4>{"fixed","cycle_empty","cycle_redundant","cycle_active"}[k]<<',';
      counted[u][k].print(stats);
    }
    cout<<"n="<<n<<" full graph visited "<<ns<<" states"<<endl;
 }
 return 0;
}
