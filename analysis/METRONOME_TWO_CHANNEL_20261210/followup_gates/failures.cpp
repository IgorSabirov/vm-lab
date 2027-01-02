#define main original_main
#include "src/r130_base.cpp"
#undef main
#include <map>
#include <tuple>
// Report every applicable local obstruction. Patterns can co-occur.
int obstructions(const Ring&r){
    int n=r.size(),offset=merge(r.back().w,r[0].w)?1:0;
    int predicted_len=n,mask=0;
    for(int u=0;u<n;){
        const int j=(u+offset)%n;
        auto a=r[j],b=r[(j+1)%n];
        if(merge(a.w,b.w)){
            auto c=r[(j+2)%n];auto f=faces(a.p,c.p);
            if(find(f.begin(),f.end(),b.p)==f.end())mask|=1;
            --predicted_len;u+=2;
        }else{
            if(a.w==3||a.w==12){
                auto f=faces(a.p,b.p);
                if(none_of(f.begin(),f.end(),[&](P p){return !occupied(r,p);}))mask|=2;
                ++predicted_len;
            }
            ++u;
        }
    }
    if(predicted_len<3)mask|=4;
    return mask?mask:8;
}
int main(){
    ifstream initial_in("src/initial_P.tsv");int p0;
    map<tuple<int,int,int,int,int>,int> stats;
    for(int i=0;i<65536;i++){
        if(!(initial_in>>p0))throw runtime_error("degree table");
        Ring r={{{0,0,0},i>>12},{{1,1,0},i>>8&15},{{1,0,1},i>>4&15},{{0,1,1},i&15}};
        int p=p0;
        for(int t=0;t<50;t++){
            auto v=choices(r,FREE);int cause=v.empty()?obstructions(r):0;
            stats[{t,p,p0,(int)r.size(),cause}]++;
            if(v.empty())break;p=indegree(v[0],FREE);r=Q(v[0],t%2);
        }
    }
    ofstream out("results/hazard_geometry.csv");out<<"t,P,P0,length,obstruction_mask,words\n";
    for(auto&[k,n]:stats){auto [t,p,p0,len,cause]=k;out<<t<<','<<p<<','<<p0<<','<<len<<','<<cause<<','<<n<<'\n';}
}
