#define main original_main
#include "src/r130_base.cpp"
#undef main
#include <map>
#include <set>
#include <sstream>
Ring start_ring(int id){
    return {{{0,0,0},id>>12},{{1,1,0},(id>>8)&15},{{1,0,1},(id>>4)&15},{{0,1,1},id&15}};
}
bool active(const Ring&r){
    for(size_t i=0;i<r.size();i++){
        int a=r[i].w,b=r[(i+1)%r.size()].w;
        if(a==3 || a==12 || merge(a,b))return true;
    }
    return false;
}
int main(){
    ifstream src("src/free_certificates.csv");string line;getline(src,line);
    ofstream out("results/quarter.csv");
    out<<"word,period,cycle_entry,min_cycle_length,max_cycle_length,active_ticks_on_cycle,passive_first_eight,transport_return,candidate_mask_pair,seen_12121212\n";
    for(int id=0;id<65536;id++){
        getline(src,line);replace(line.begin(),line.end(),',',' ');istringstream row(line);
        int word,rep,per,dead;row>>word>>rep>>per>>dead;if(word!=id)throw runtime_error("word index");
        Ring start=start_ring(id),r=start;
        int minlen=100000,maxlen=0,nactive=0;bool alt=false;
        if(per==8 || id==0x3333)
            for(int t=0;t<(per==8?rep:50);t++){
                if(per!=8 || t>=rep-per){
                    minlen=min(minlen,(int)r.size());maxlen=max(maxlen,(int)r.size());nactive+=active(r);
                    if(r.size()==8){bool matches=true;for(int i=0;i<8;i++)matches&=((r[i].w==1||r[i].w==2)&&r[i].w!=r[(i+1)%8].w);alt|=matches;}
                }
                auto v=choices(r,FREE);if(v.empty())break;r=Q(v[0],t%2);
            }
        r=start;bool passive=true;
        int mask_a=0,mask_b=0;
        for(Node n:r){mask_a|=1<<((n.w&1)+((n.w&4)/2));mask_b|=1<<(((n.w&2)/2)+((n.w&8)/4));}
        for(int t=0;t<8;t++){passive&=!active(r);r=Q(r,t%2);}
        out<<id<<','<<per<<','<<(per>0?rep-per:-1)<<','<<(maxlen?minlen:-1)<<','<<maxlen<<','<<nactive<<','<<passive<<','<<same(r,start)<<','<<16*mask_a+mask_b<<','<<alt<<'\n';
    }
}
