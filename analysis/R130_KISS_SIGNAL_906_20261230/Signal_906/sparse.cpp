// Exploratory extension. At most two changed centres on a constant background, modulo rotation.
#define main original_scan
#include "scan/scan.cpp"
#undef main
#include <map>
#include <set>
using CountMap=map<array<int,4>,pair<int,string>>;
void test(const string&w, CountMap& out){
    Ring x,y;int k=0,d=w.size();
    x.reserve(5*d);y.reserve(5*d);
    for(auto c:w){
        int z=c>='A'?c-'A'+10:c-'0';
        for(int u:{0,9,z,6}){x.push_back({u,u?k:-1,u?k:-1});k+=u!=0;}
    }
    string ini=col(x,d); int exit=0,hit=0,miss=0;
    for(int t=1;t<=46;t++){
        for(auto&q:x)q.s=layer[0][q.s];
        transport(x,y,-1);inter(y,x);
        if(!exit&&int(x.size())!=d*(t%3==1?3:4))exit=t;
        if(t==23){hit=col(x,d)==shift(ini,-23);if(!hit)break;}
        if(t>23 && col(x,d)!=shift(ini,-t)){miss=t;break;}
    }
    auto& rec=out[{d,exit,hit,miss}];if(!rec.first++)rec.second=w;
}
int main(){
    for(int m=0;m<16;m++){
        int v=(m>>2)|((m&3)<<2);if((m&5)&&(m&10))v^=m&12;layer[0][v]=m;
    }
    CountMap out;
    string alpha="679BDEF";
    for(int d=9;d<=40;d++){
        for(char bg:alpha){
            string w(d,bg);test(w,out);
            for(char i:alpha)if(i!=bg){
                w[0]=i;test(w,out);
                for(int pos=1;pos<=d/2;pos++)for(char j:alpha)if(j!=bg &&(2*pos!=d||j>=i)){
                    w[pos]=j;test(w,out);w[pos]=bg;
                }
            }
        }
    }
    cout<<"d,exit_magnitude,hit_minus23,first_miss_magnitude,classes,example\n";
    for(auto &[key,val]:out)cout<<key[0]<<','<<key[1]<<','<<key[2]<<','<<key[3]<<','<<val.first<<','<<val.second<<'\n';
}
