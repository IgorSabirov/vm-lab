// Test S-J, counts of S and J, count of A ports eligible for active().
// For reverse direction check active after I, before the next L^{-1}.
#define main unused_pairs
#include "../synch/pair.cpp"
#undef main
#include <sstream>
int active(const W& w){
 int n=0;for(int m:w) n+=bool((m&5)&&(m&10)&&((m&5)!=((m&10)>>1)));
 return n;
}
int main(){
 prepare(-1);
 ifstream g("allcol/actual_paths.csv");string row;getline(g,row);
 cout<<"orbit,phase,preI,other,minimum,minimum_delayed,first_length,first_counts,first_active,first_label_free,period\n";
 while(getline(g,row)){
   istringstream t(row);string r[8];for(auto&f:r)getline(t,f,',');
   if(stoi(r[5])<0)continue;
   assert(r[0]=="-1");
   W x=dec(r[3]),y=dec(r[4]),origx=x,origy=y;
   int len=-1,num=-1,gate=-1,type=-1;
   int h=0;
   for(;;h++){
     Obs a=rewrite(x,-1),b=rewrite(y,-1);
     if(!h)assert(a.action!=b.action);
     assert(a.e==b.e);
     if(len<0&&x.size()!=y.size())len=h;
     if(gate<0&&active(x)!=active(y))gate=h+1;
     int u[5]={};
     for(auto j:a.action)u[j]++;
     for(auto j:b.action)u[j]--;
     if(num<0&&(u[1]+u[2]||u[3]+u[4]))num=h;
     if(type<0&&(u[1]||u[2]||u[3]||u[4]))type=h;
     turn(x);turn(y);shift(x,-1);shift(y,-1);
     if((h+1)%36==0&&rotation(x,origx)>=0&&rotation(y,origy)>=0)break;
     assert(h<720);
   }
   for(int i=1;i<=6;i++)cout<<r[i]<<",";
   cout<<len<<","<<num<<","<<gate<<","<<type<<","<<h+1<<"\n";
 }
}
