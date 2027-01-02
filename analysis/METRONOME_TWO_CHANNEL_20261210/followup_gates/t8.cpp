#define main original_main
#include "src/r130_base.cpp"
#undef main
#include <sstream>
#include <map>
#include <deque>
#include <set>
// Translation/cyclic list origins are exact symmetries. Rotation and reflection are kept.
Ring normalize(Ring r){
    auto it=min_element(r.begin(),r.end(),[](auto&a,auto&b){return lexp(a.p,b.p);});
    rotate(r.begin(),it,r.end());P origin=r[0].p;
    for(auto &n:r){n.p.x-=origin.x;n.p.y-=origin.y;n.p.z-=origin.z;}return r;
}
string key(const Ring&r,int phase){
    ostringstream f;f<<phase;for(auto n:r)f<<';'<<n.p.x<<','<<n.p.y<<','<<n.p.z<<','<<n.w;return f.str();
}
Ring init(int id){
    return {{{0,0,0},id>>12},{{1,1,0},(id>>8)&15},{{1,0,1},(id>>4)&15},{{0,1,1},id&15}};
}
struct State{Ring r;int phase,depth,target;};
struct Prev{Ring r;int phase;};
vector<Prev> inverse_step(const Ring&y,int phase){
    auto mid=Q(y,phase,true);vector<Prev> result;
    for(auto&x:choices(mid,ALL)){
        auto fwd=choices(x,FREE);
        if(fwd.size()==1&&same(mid,fwd.front())){
            if(!same(Q(fwd.front(),1-phase),y))throw runtime_error("failed forward edge");
            result.push_back({normalize(x),1-phase});
        }
    }
    return result;
}
int main(){
    map<string,int> ids;vector<State> nodes;
    auto add=[&](Ring r,int p,int depth,int target){
        r=normalize(r);auto k=key(r,p);
        auto [it,inserted]=ids.emplace(k,nodes.size());
        if(inserted)nodes.push_back({move(r),p,depth,target});return it->second;
    };
    string line;ifstream certificates("src/free_certificates.csv");getline(certificates,line);
    while(getline(certificates,line)){
        replace(line.begin(),line.end(),',',' ');int word,rep,per,dead;istringstream(line)>>word>>rep>>per>>dead;
        if(per!=8)continue;
        auto r=init(word);
        for(int t=0;t<8;t++){
            add(r,t%2,0,-1);auto v=choices(r,FREE);r=Q(v.at(0),t%2);
        }
    }
    size_t cores=nodes.size();if(cores!=33088)throw runtime_error("core count");
    ofstream edges("results/preimage_edges.csv");edges<<"parent,target,parent_depth,target_depth,parent_length,target_length\n";
    size_t examined=0;
    for (;examined<nodes.size();examined++){
        auto s=nodes[examined];
        for(auto &pr:inverse_step(s.r,s.phase)){
            int n=pr.r.size();int id=add(move(pr.r),pr.phase,s.depth+1,examined);
            edges<<id<<','<<examined<<','<<nodes[id].depth<<','<<s.depth<<','<<n<<','<<s.r.size()<<'\n';
        }
        if(nodes.size()>500000){cerr<<"frontier not exhausted\n";break;}
    }
    ofstream state("results/preimage_nodes.csv");state<<"id,phase,depth,length,towards_cycle,key\n";
    for(size_t i=0;i<nodes.size();i++){auto &s=nodes[i];state<<i<<','<<s.phase<<','<<s.depth<<','<<s.r.size()<<','<<s.target<<",\""<<key(s.r,s.phase)<<"\"\n";}
    ofstream status("results/bfs_status.csv");status<<"core,visited,expanded,complete\n"<<cores<<','<<nodes.size()<<','<<examined<<','<<(examined==nodes.size())<<'\n';
    // Distinct parent sets at the same 3333 target, at each convention, recorded explicitly.
    ofstream check("results/3333.csv");check<<"convention,word,positions_and_symbols\n";
    auto y=init(0x3333);auto mid=Q(y,0,true);
    for(auto pol:{ALL,HEIGHT,FREE,FIXED}){
        for(auto &parent:choices(mid,ALL)){
            auto v=choices(parent,pol);
            if(none_of(v.begin(),v.end(),[&](auto&x){return same(x,mid);}))continue;
            string w;for(auto n:parent)w+="0123456789abcdef"[n.w];
            check<<int(pol)<<','<<w<<",\""<<key(normalize(parent),1)<<"\"\n";
        }
    }
    cout<<"vertices "<<nodes.size()<<", expanded "<<examined<<endl;
}
