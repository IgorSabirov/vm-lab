#define main original_main
#include "src/r130_base.cpp"
#undef main
string symbols(const Ring&r){string out;for(auto&x:r)out+="0123456789abcdef"[x.w];return out;}
int main(){
    ofstream f("results/examples.csv");f<<"start,t,before_I,after_I,after_Q,length_after_Q\n";
    for(int id:{0x3333,0x0483}){
        Ring ring={{{0,0,0},id>>12},{{1,1,0},(id>>8)&15},{{1,0,1},(id>>4)&15},{{0,1,1},id&15}};
        for(int t=0;t<50;t++){
            auto v=choices(ring,FREE);if(v.empty())break;
            auto next=Q(v[0],t%2);f<<hex<<id<<dec<<','<<t<<','<<symbols(ring)<<','<<symbols(v[0])<<','<<symbols(next)<<','<<next.size()<<'\n';ring=next;
        }
    }
}
