// All balanced starts, no gap or colour partition counting.
#include <iostream>
#include <fstream>
#include <cstdint>
#include <set>
#include <cassert>
using namespace std;
using U=uint32_t;
U rev(U x,unsigned n){
    x=(x>>1 &0x55555555u)|((x&0x55555555u)<<1);
    x=(x>>2 &0x33333333u)|((x&0x33333333u)<<2);
    x=(x>>4 &0x0f0f0f0fu)|((x&0x0f0f0f0fu)<<4);
    x=__builtin_bswap32(x);
    return x>>(32-n);
}
int main(int argc,char** argv){
    assert(argc==2);
    ofstream out(argv[1]);
    out<<"n,A,S,P,M,D,V,G,H,alternating,fixed_limits,R,self_R,pairs_R,persistent_R,max_finite_tau,starts_balanced\n";
    for(int n=2;n<=26;n+=2){
        U mask=(1u<<n)-1;
        auto left=[&](U x){return ((x<<1)&mask)|(x>>(n-1));};
        auto right=[&](U x){return (x>>1)|((x&1)<<(n-1));};
        auto J=[&](U x){return rev(x,n)^mask;};
        auto F=[&](U x){return x^((x^left(x))&(x^right(x)));};
        auto sym=[&](U x){U z=J(x);for(U y=x;;){if(z==y)return true;y=left(y);if(y==x)return false;}};
        uint64_t A=0,S=0,H=0,V=0,G=0,N=0,P=0,M=0,D=0,C=0,L=0,R=0,RS=0,RP=0,RD=0;
        int maxT=0;
        for(U x=(1u<<(n/2))-1; x<=mask;){
            ++N;U y=x;int t=0;
            bool alt=left(x)==(mask^x);
            for(;;){
                if(alt)break;
                U z=F(y);if(z==y)break;
                y=z;++t;assert(t<=n);
                if(2*__builtin_popcount(y)!=n)break;
            }
            if(2*__builtin_popcount(y)==n){
                ++A;C+=alt;S+=(x==J(x));H+=(y==J(y));
                L+=(!alt && x==y);
                if(x<J(x)){++P;M+=(J(y)==y);D+=(J(y)!=y);}
                bool sv=sym(x),sg=sym(y);V+=sv;G+=sg;
                U mini=x;
                for(U r=left(x);r!=x;r=left(r))mini=min(mini,r);
                if(mini==x){++R;RS+=sv;RP+=!sv;RD+=!sg;}
            }else maxT=max(maxT,t);
            // next combination with equal weight
            U l=x&-x, r=x+l;x=(((r^x)>>2)/l)|r;
        }
        assert(A==S+2*P && M+D==P && RP%2==0 && RD%2==0);
        out<<n<<','<<A<<','<<S<<','<<P<<','<<M<<','<<D<<','<<V<<','<<G<<','<<H<<','<<C<<','<<L<<','<<R<<','<<RS<<','<<RP/2<<','<<RD/2<<','<<maxT<<','<<N<<'\n';
    }
}
