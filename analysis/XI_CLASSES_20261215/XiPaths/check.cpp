// Independent direct transport of literal signs, with comparisons for k=2,4 up to n=12.
#include <array>
#include <cstdio>
#include <cstdint>
#include <set>
#include <algorithm>
#include <cassert>
using namespace std;
using field = array<int8_t,48>;
struct result { int code; uint64_t state; unsigned mask; };
result evolve(field x,int n,bool latch) {
    unsigned prior=0;
    // No switch additions and no output for a given state implies an exact loop
    // on revisit. Abort rather than classify on a timeout.
    set<pair<field,unsigned>> seen;
    for (;;) {
        unsigned eff = latch ? prior : 0u;
        for(int i=0;i<n;i++){
            if(x[i]!=x[n+i] && x[i]==x[3*n+i] && x[n+i]==x[2*n+i])eff|=1u<<i;
        }
        if(!seen.emplace(x,eff).second)return {0,0,0};
        field y{};
        for(int i=0;i<n;i++)for(int j=0;j<2;j++){
            int d=j?-1:1;
            y[j*n+(i+n+d)%n]=x[(2+j)*n+i];
            y[(2+(j^((eff>>i)&1)))*n+i]=x[j*n+i];
        }
        if(x==y){
            uint64_t bits=0;
            for(int a=0;a<4*n;a++) if(x[a]!=((a/n)%2 ? -1:1)) bits|=uint64_t(1)<<a;
            if(bits==0 && eff==0) return {1,0,0};
            int turns=0, a=-1,b=-1;
            for(int i=0;i<n;i++)if(eff>>i&1){ if(!turns)a=i;else b=i; turns++; }
            if(turns==2 && b-a==n/2 && __builtin_popcountll(bits)==2*n)return {3,bits,eff};
            return {2,0,0};
        }
        x=y; prior=eff;
    }
}
void walk(int n,int left,int pos,field& x) {
    if(!left) {
        for(int mode=0;mode<2;mode++){
            auto r=evolve(x,n,mode);
            printf("%d %llu %u%c",r.code,(unsigned long long)r.state,r.mask,mode?'\n':' ');
        }
        return;
    }
    for(int i=pos;i<=4*n-left;i++){ x[i]*=-1;walk(n,left-1,i+1,x);x[i]*=-1; }
}
int main(){
    for(int n=4;n<=12;n+=2){
        field x{};
        for(int j=0;j<4*n;j++) x[j]=((j/n)%2)?-1:1;
        walk(n,2,0,x);walk(n,4,0,x);
    }
}
