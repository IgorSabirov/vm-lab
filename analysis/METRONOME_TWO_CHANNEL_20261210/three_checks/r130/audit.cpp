#define main sim_main
#include "run.cpp"
#undef main
int main(){
 int id;
 while(cin>>id) {
    Ring r={{{0,0,0},id>>12},{{1,1,0},(id>>8)&15},{{1,0,1},(id>>4)&15},{{0,1,1},id&15}};
    int phase=0;
    for(int t=0;t<=6;t++){
       auto v=choices(r,FREE);auto y=Q(r,phase,true);
       cout<<id<<" "<<t<<" "<<choices(r,HEIGHT).size()<<" "<<indegree(y,FREE)<<" "<<indegree(y,HEIGHT)<<" "<<choices(y,ALL).size()<<" "<<r.size()<<"\n";
       if(v.empty())break;r=Q(v[0],phase);phase=1-phase;
    }
 }
}
