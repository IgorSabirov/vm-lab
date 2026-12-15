#define main base_main
#include "classes.cpp"
#undef main
int main(int argc,char**argv){
 if(argc!=2)return 2;
 ofstream f(string(argv[1])+"/zero_target.csv");f<<"n,target,at_target,at_target_with_original_mask\n";
 for(n=3;n<=12;n++){
   M=(1u<<n)-1;
   U q=M/3;
   X flow={0,M,0,M},alt={q,M^q,M^q,q};
   int flow_count=0,alt_count=0;
   for(U i=0;i<=M;i++)for(U j=0;j<=M;j++){
     auto x=evolve(X{i,M^i,j,M^j});
     if(x.period>1)continue;
     if(x.start==flow){assert(!x.reg);flow_count++;}
     if(n%2==0 && x.start==alt){assert(x.reg==M);alt_count++;}
   }
   assert(flow_count==1);
   f<<n<<",flow,"<<flow_count<<","<<flow_count<<"\n";
   if(!(n%2))f<<n<<",alt,"<<alt_count<<","<<alt_count<<"\n";
 }
 return 0;
}
