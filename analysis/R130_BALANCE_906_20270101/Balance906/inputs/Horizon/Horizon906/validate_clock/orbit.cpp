/* Independent census of QD using combined time and rotation orbits.
   Slot i occupies bits [4i,4i+3]. No parent implementation is imported. */
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <numeric>
#include <vector>
using U = uint32_t;
using Histogram = std::map<int,int>;
struct Ring {
    int n;
    U bound, mask;
    std::array<std::array<U,16>,3> table{};
    explicit Ring(int size) : n(size), bound(U(1)<<(4*n)), mask(bound-1) {
        for(auto& row : table) std::iota(row.begin(),row.end(),0u);
        for(auto cycle : {std::array<U,4>{2,1,9,6}, std::array<U,4>{10,5,13,14}})
            for(int j=0;j<4;++j)
                for(int sign : {-1,1})
                    table[1+sign][cycle[j]]=cycle[(j+sign+4)%4];
    }
    U rot(U x) const {return (x>>4)|((x&15u)<<(4*(n-1)));}
    U invrot(U x) const {return ((x<<4)&mask)|(x>>(4*(n-1)));}
    U D(U x,int sign) const {
        U y=0, left=invrot(x), right=rot(x);
        for(int i=0;i<n;++i,x>>=4,left>>=4,right>>=4){
            int k=int((left&3u)==3u)-int((right&3u)==3u);
            y|=table[1+sign*k][x&15u]<<(4*i);
        }
        return y;
    }
    U F(U x) const {
        U d=D(x,1);
        return (d&0xaaaaau)|(rot(d)&0x55555u);
    }
    U inverse(U x) const {
        return D((x&0xaaaaau)|(invrot(x)&0x55555u),-1);
    }
    void count() const {
        std::vector<uint8_t> seen(bound);
        Histogram index,quotient;
        U checked=0;
        for(U x=0;x<bound;++x){
            if(seen[x])continue;
            std::vector<U> copies;
            U y=x;
            do{copies.push_back(y);y=rot(y);}while(y!=x);
            int s=int(copies.size());
            assert(n%s==0);
            int t=0, d=0;
            for(;;){
                U z=y;
                do{
                    assert(!seen[z]);
                    seen[z]=1;
                    ++checked;
                    assert(inverse(F(z))==z && F(rot(z))==rot(F(z)));
                    z=rot(z);
                }while(z!=y);
                y=F(y);
                ++t;
                auto it=std::find(copies.begin(),copies.end(),y);
                if(it!=copies.end()){
                    d=int(it-copies.begin());
                    break;
                }
            }
            int g=std::gcd(s,d), period=t*(s/g);
            assert(period*g==t*s);
            quotient[t]+=1;
            index[period]+=g;
            // Direct return check from this representative, independent of gcd.
            y=F(x);
            int raw=1;
            while(y!=x){assert(raw<period);y=F(y);++raw;}
            assert(raw==period);
        }
        assert(checked==bound);
        for(int mode=0;mode<2;++mode)
            for(auto [period,number] : (mode?quotient:index))
                std::cout<<n<<','<<mode<<','<<period<<','<<number<<'\n';
    }
};
int main(){
    std::cout<<"n,cyclic,period,orbits\n";
    for(int n=1;n<=5;++n)Ring(n).count();
}
