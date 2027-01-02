#define main original_main
#include "src/r130_base.cpp"
#undef main
#include <unordered_map>
#include <map>
#include <sstream>

Ring initial(int id){
    return {{{0,0,0},id>>12},{{1,1,0},(id>>8)&15},{{1,0,1},(id>>4)&15},{{0,1,1},id&15}};
}
// Canonical cyclic list with absolute FCC positions, all symbols, transport phase and direction.
// The empty key is the single absorbing state. Names are passive in this observable.
string encode(const Ring&r,int phase,int direction=1){
    if(r.empty())return {};
    int begin=min_element(r.begin(),r.end(),[](const Node&a,const Node&b){return lexp(a.p,b.p);})-r.begin();
    string k(1,char(2*phase+(direction==1?0:1)));
    for(size_t j=0;j<r.size();j++){
        auto v=r[(begin+j)%r.size()];
        for(int x:{v.p.x,v.p.y,v.p.z}){
            if(x< -128||x>127)throw runtime_error("coordinate range");
            k+=char(x+128);
        }
        k+=char(v.w);
    }
    return k;
}
Ring decode(const string&k){
    Ring r;for(size_t j=1;j<k.size();j+=4)
        r.push_back({{(unsigned char)k[j]-128,(unsigned char)k[j+1]-128,(unsigned char)k[j+2]-128},(unsigned char)k[j+3]});
    return r;
}
int start_id(const Ring&r){
    if(r.size()!=4)return -1;
    auto ref=initial(0);int j=min_element(r.begin(),r.end(),[](auto&a,auto&b){return lexp(a.p,b.p);})-r.begin();
    int id=0;for(int i=0;i<4;i++){Node v=r[(i+j)%4];if(!(v.p==ref[i].p))return -1;id=id*16+v.w;}return id;
}
// Probability in units of the uniform probability of one starting word.
// Enumeration of all feasible parents, including off-trajectory parents.
using Cache=unordered_map<string,double>;
double backward(const Ring&r,int t,vector<Cache>&cache){
    if(t==0)return start_id(r)>=0;
    string k=encode(r,t%2);
    auto it=cache[t].find(k);if(it!=cache[t].end())return it->second;
    Ring mid=Q(r,t%2,true);
    double mass=0;
    for(const auto& parent:choices(mid,ALL)){
        auto options=choices(parent,HEIGHT);
        int hits=count_if(options.begin(),options.end(),[&](const Ring&v){return same(v,mid);});
        if(hits)mass+=backward(parent,t-1,cache)*hits/options.size();
    }
    if(cache[t].size()<12000)cache[t].emplace(move(k),mass);
    return mass;
}
double arrived_mass(const Ring&mid,const Ring&prev,double prev_mass,int degree,int t,vector<Cache>&cache){
    double m=prev_mass/degree;
    for(const auto& parent:choices(mid,ALL)){
        if(same(parent,prev))continue;
        auto opts=choices(parent,HEIGHT);
        int hits=count_if(opts.begin(),opts.end(),[&](const Ring&x){return same(mid,x);});
        if(hits)m+=backward(parent,t,cache)*hits/opts.size();
    }
    return m;
}
struct Cohort{int phase=0,dir=1,P=0;double weight=1;Ring r;};
struct Group{long n=0,npos=0;double sum=0;void add(int p){n++;if(p){npos++;sum+=log2(p);}}};
void exact_random_prefix(int limit){
    unordered_map<string,double> pop;
    for(int i=0;i<65536;i++)pop.emplace(encode(initial(i),0),1.);
    ofstream out("results/exact_random.csv");out<<"t,states,H_bit,grave_probability\n"<<setprecision(16);
    for(int t=0;t<=limit;t++){
        double h=0,tot=0;for(auto&[k,w]:pop){double p=w/65536;h-=p*log2(p);tot+=p;}if(abs(tot-1)>1e-9)throw runtime_error("mass");
        out<<t<<','<<pop.size()<<','<<h<<','<<(pop.count("")?pop.at("")/65536:0.)<<endl;
        // Independently invert a deterministic sample of enumerated endpoints.
        vector<Cache> cache(t+1);size_t row=0;
        for(const auto& [k,w]:pop){
            if(!k.empty() && (row++%257==0)){
                const double via_reverse=backward(decode(k),t,cache);
                if(abs(via_reverse-w)>1.e-10*max(1.,w))throw runtime_error("backward probability disagrees");
            }
        }
        if(t==limit)break;
        unordered_map<string,double> next;
        for(const auto& [k,w]:pop){
            if(k.empty()){next[""]+=w;continue;}auto v=choices(decode(k),HEIGHT);
            if(v.empty())next[""]+=w;
            for(const auto&mid:v)next[encode(Q(mid,t%2),1-t%2)]+=w/v.size();
        }
        pop.swap(next);
    }
}
int main(int argc,char**argv){
    string mode=argv[1];
    if(mode=="prefix"){exact_random_prefix(stoi(argv[2]));return 0;}
    int seed=stoi(argv[2]),H=50;
    bool rnd=mode=="random",reflect=mode=="bounce";
    vector<int>d0(65536),death(65536);
    ifstream info("src/start_meta.tsv");
    for(int i=0;i<65536;i++)if(!(info>>d0[i]>>death[i]))throw runtime_error("start metadata");
    mt19937_64 rng(seed);
    vector<Cache> cache(H+1);
    vector<Cohort> a(65536);
    for(int i=0;i<65536;i++){a[i].r=initial(i);a[i].P=d0[i];}
    string tag=mode+"_"+to_string(seed);
    ofstream ent("results/"+tag+"_entropy.csv");
    ent<<"t,survivors,distinct_empirical,empirical_H_bit,live_surprisal_contribution,grave_probability,H_marginal_bit\n"<<setprecision(15);
    ofstream hist,horiz;
    if(mode=="free"){
        hist.open("results/hazard_counts.csv");hist<<"t,P,at_risk,fail_next,fail_one_step_later,at_risk_one_step_later\n";
        horiz.open("results/landmarks.csv");horiz<<"t,cohort,count,P0,mean_logP\n"<<setprecision(15);
    }
    for(int t=0;t<=H;t++){
        unordered_map<string,int> counts;double live_term=0;int live=0;
        map<int,array<int,4>> risks;map<string,Group> groups;
        for(int i=0;i<65536;i++){
            auto& s=a[i];++counts[encode(s.r,s.phase,s.dir)];
            if(s.r.empty())continue;
            ++live;
            if(rnd)live_term+=(16-log2(s.weight))/65536;
            if(mode=="free"){
                int fail=death[i];auto& risk=risks[s.P];++risk[0];risk[1]+=(fail==t+1);
                risk[2]+=(fail==t+2);risk[3]+=(fail!=t+1);
                groups[fail==t+1?"next_dead":"next_survive"].add(s.P);
                groups[fail?"dead_by_50":"alive_at_50"].add(s.P);
                groups[fail?"initial_P_dead_by_50":"initial_P_alive_at_50"].add(d0[i]);
            }
        }
        double hp=0;for(auto& [k,n]:counts){double p=n/65536.;hp-=p*log2(p);}
        double grave=(65536-live)/65536.;
        double hm=rnd?(live_term-(grave?grave*log2(grave):0)):hp;
        ent<<t<<','<<live<<','<<counts.size()<<','<<hp<<','<<(rnd?live_term:hp+(grave?grave*log2(grave):0))<<','<<grave<<','<<hm<<endl;
        if(mode=="free"&&t<H){
            for(auto&[p,v]:risks)hist<<t<<','<<p<<','<<v[0]<<','<<v[1]<<','<<(t<H-1?to_string(v[2]):"")<<','<<(t<H-1?to_string(v[3]):"")<<'\n';
            for(auto&[label,g]:groups)horiz<<t<<','<<label<<','<<g.n<<','<<g.n-g.npos<<','<<(g.npos?g.sum/g.npos:0)<<'\n';
        }
        if(t==H)break;
        for(auto& s:a){
            if(s.r.empty())continue;
            auto opts=s.dir==1?choices(s.r,rnd?HEIGHT:(reflect?FIXED:FREE)):choices(Q(s.r,s.phase,true),FIXED);
            if(opts.empty()){
                if(reflect)s.dir=-s.dir;else s.r.clear();
                continue;
            }
            size_t j=(rnd&&opts.size()>1)?uniform_int_distribution<int>(0,opts.size()-1)(rng):0;
            if(rnd)s.weight=arrived_mass(opts[j],s.r,s.weight,opts.size(),t,cache);
            if(mode=="free")s.P=indegree(opts[j],FREE);
            s.r=s.dir==1?Q(opts[j],s.phase):opts[j];
            s.phase=1-s.phase;
        }
    }
    return 0;
}
