#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
using namespace std;
using W=uint32_t;
int n;
W mask;
void require(bool ok){if(!ok) throw runtime_error("exact test failed n="+to_string(n));}
W left1(W a){return mask&((a<<1)|(a>>(n-1)));}
W right1(W a){return mask&((a>>1)|(a<<(n-1)));}
struct State{
    W gp,gm,ep,em,b;
    bool operator==(const State& q)const{
        return gp==q.gp&&gm==q.gm&&ep==q.ep&&em==q.em&&b==q.b;
    }
    bool visible()const{return ((gp^gm)&(ep^em))!=mask;}
    void step(){
        b|=(gp^gm)&~((gp^em)|(gm^ep));
        W delta=b&(gp^gm);
        *this={left1(ep),right1(em),gp^delta,gm^delta,b};
    }
};
void bulk(ofstream& out,ofstream& sectors){
    W a=0; for(int i=0;i<n;i+=2) a|=1u<<i;
    auto alternating=[&](W x){return n%2==0&&(x==a||x==(mask^a));};
    auto flat=[](W x){return x==0||x==mask;};
    uint64_t total[4]={}, count_e[4]={};
    uint64_t post=0, erased=0;
    int max_repeat=0;
    for(W e=0;e<=mask;++e){
        fill(count_e,count_e+4,0);
        for(W g=0;g<=mask;++g){
            State x{g,g^mask,e,e^mask,0};
            int found=0;
            array<State,18> h;
            h[0]=x;
            for(int t=1;;++t){
                require(t<18);
                x.step();
                if(flat(e)){
                    if(t==1){
                        require((x==State{e,e^mask,e,e^mask,g^e}));
                        ++post;
                    }
                    if(t==3){
                        // G^+_i = g_(i-1), G^-_i = -g_(i+1), E remains hidden.
                        require(x.gp==left1(g)&&x.gm==(right1(g)^mask)&&(x.ep^x.em)==mask);
                    }
                }
                if(t==2&&alternating(e)){
                    require((x==State{e^mask,e,e,e^mask,mask}));++erased;
                }
                if(x.visible()){found=t;break;}
                bool repeated=false;
                for(int j=0;j<t;++j) if(h[j]==x){repeated=true;break;}
                h[t]=x;
                if(repeated){max_repeat=max(max_repeat,t);break;}
            }
            int predicted=flat(e)?((flat(g)||alternating(g))?0:3):(alternating(e)?0:1);
            if(found!=predicted) cerr<<"n,g,e,actual,predicted "<<n<<" "<<g<<" "<<e<<" "<<found<<" "<<predicted<<"\n";
            require(found==predicted);
            ++total[found];++count_e[found];
        }
        sectors<<n<<','<<e<<','<<count_e[1]<<','<<count_e[2]<<','<<count_e[3]<<','<<count_e[0]<<'\n';
    }
    out<<n<<','<<uint64_t(1ULL<<(2*n))<<','<<total[1]<<','<<total[2]<<','<<total[3]<<','<<total[0]<<','<<max_repeat<<','<<post<<','<<erased<<'\n';
}
void seed(int a,int b,ofstream& out){
    State x{mask,0,mask,0,0};string events,flips,word;
    for(int k:{a,b})if(k>=0){
        W* p=(k<2*n)?(k%2?&x.gm:&x.gp):(k%2?&x.em:&x.ep);
        *p^=1u<<((k/2)%n);
        if(!flips.empty())flips+=' ';
        flips+=to_string(k);
    }
    for(int t=0;t<4*n;++t){
        W old=x.b;
        x.step();
        for(W added=x.b^old;added;added&=added-1){
            if(!events.empty()) events+=' ';
            events+=to_string(t)+":"+to_string(__builtin_ctz(added));
        }
    }
    for(int k=0;k<4*n;k++){
        W val=(k<2*n)?(k%2?x.gm:x.gp):(k%2?x.em:x.ep);
        word+=((val>>((k/2)%n))&1)?'+':'-';
    }
    int m=__builtin_popcount(x.gp^mask)+__builtin_popcount(x.gm)+__builtin_popcount(x.ep^mask)+__builtin_popcount(x.em);
    out<<n<<','<<flips<<','<<events<<','<<m<<','<<word<<'\n';
}
int main(int argc,char**argv){
    if(argc!=2)return 2;
    const string dir=string(argv[1])+"/";
    ofstream a3(dir+"A3_new.csv"),out(dir+"B1.csv"),sectors(dir+"B1_by_E.csv");
    a3<<"n,flipped,events,final_m,last_state\n";
    out<<"n,all,t1,t2,t3,never,max_time_to_repeat,return_tests,erase_tests\n";
    sectors<<"n,e,t1,t2,t3,never\n";
    for(n=3;n<=16;++n){
        mask=(1u<<n)-1;
        if(n<=12) bulk(out,sectors);
        seed(-1,-1,a3);
        for(int i=0;i<4*n;++i)seed(i,-1,a3);
        for(int i=0;i<4*n;++i)for(int j=i+1;j<4*n;++j)seed(i,j,a3);
    }
    cout<<"Exact state evolution passed.\n";
}
