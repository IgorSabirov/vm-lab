#define main original_main
#include "src/r130_base.cpp"
#undef main
#include <set>
#include <iomanip>
#include <sstream>
#include <unordered_set>
Ring starting(int id){return {{{0,0,0},id>>12},{{1,1,0},(id>>8)&15},{{1,0,1},(id>>4)&15},{{0,1,1},id&15}};}
string relative_key(const Ring&r,int phase){
    int first=min_element(r.begin(),r.end(),[](const Node&a,const Node&b){return lexp(a.p,b.p);})-r.begin();
    string k(1,char(phase));auto o=r[first].p;
    for(size_t i=0;i<r.size();i++){
        Node n=r[(first+i)%r.size()];
        for(int v:{n.p.x-o.x,n.p.y-o.y,n.p.z-o.z,n.w}){
            if(v< -128 || v>=128)throw runtime_error("coordinate range");
            k+=char(v+128);
        }
    }
    return k;
}
int main(){
    ifstream in("src/free_certificates.csv");string line;getline(in,line);vector<int> period(65536);
    unordered_set<string> cycles;
    ofstream states("results/period8_states.csv");
    states<<"word,t,n_sites,ambient_P,outdegree,alternative_upper_placements\n";
    for(int i=0;i<65536;i++){
        getline(in,line);replace(line.begin(),line.end(),',',' ');int id,rep,dead;istringstream(line)>>id>>rep>>period[i]>>dead;
        if(id!=i)throw runtime_error("order");
        if(period[i]!=8)continue;
        auto r=starting(i);
        for(int t=0;t<8;t++){
            cycles.insert(relative_key(r,t%2));
            auto v=choices(r,FREE);int P=indegree(Q(r,t%2,true),FREE);
            states<<i<<','<<t<<','<<r.size()<<','<<P<<','<<v.size()<<','<<choices(r,HEIGHT).size()<<'\n';
            r=Q(v.at(0),t%2);
        }
        if(!same(r,starting(i)))throw runtime_error("absolute closure");
    }
    ofstream arrivals("results/basin.csv");arrivals<<"t,first_external_arrivals,known_cycle_starts,distinct_cycle_keys\n";
    vector<int> flux(51);
    for(int i=0;i<65536;i++)if(period[i]!=8){
        auto r=starting(i);for(int t=0;t<=50;t++){
            // Exact cycle library contains only rings of length 4 or 5.
            if(r.size()<=5 && cycles.count(relative_key(r,t%2))){flux[t]++;break;}
            if(t==50)break;
            auto v=choices(r,FREE);if(v.empty())break;r=Q(v.at(0),t%2);
        }
    }
    for(int t=0;t<=50;t++)arrivals<<t<<','<<flux[t]<<",16384,"<<cycles.size()<<'\n';
}
