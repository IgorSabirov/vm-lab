// Reproduce both reflection tests by direct mask updates on closed rings.
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

constexpr int N = 24;
using Row = std::array<uint8_t, N>;
using Integer = std::int64_t;

Row transport(const Row &x, int sign) {
    Row y{};
    for (int i=0; i<N; ++i)
        y[i] = (x[i] & 10) | (x[(i+sign+N)%N] & 5);
    return y;
}
Row collision(const Row &x, int sign) {
    Row y = x;
    constexpr int cycle[4] = {2,1,9,6};
    for (int i=0; i<N; ++i) {
        const int d = ((x[(i+N-1)%N]&3)==3) - ((x[(i+1)%N]&3)==3);
        if (d) for (int j=0; j<4; ++j)
            if (x[i]==cycle[j]) y[i]=cycle[(j+sign*d+4)%4];
    }
    return y;
}
bool returned(const Row &x, const Row &start) {
    for (int i=0; i<N; ++i) if (x[i]!=1 && x[i]!=2) return false;
    for (int k=0; k<N; ++k) {
        int j=0;
        while (j<N && x[(j+k)%N]==start[j]) ++j;
        if (j==N) return true;
    }
    return false;
}
void check(char label, std::string word, int period, Integer q0, Integer qhalf) {
    Row x{};
    for (int i=0; i<N; ++i) x[i]=word.at(i)-'0';
    const Row start=x;
    std::vector<int> b;
    b.reserve(period);
    do {
        int count=0;
        for (auto w : x) count += ((w & 3)==3);
        b.push_back(count);
        auto y=transport(collision(x,1),1);
        if (collision(transport(y,-1),-1)!=x) throw std::runtime_error("inverse");
        x=y;
        if (int(b.size())>period) throw std::runtime_error("no return");
    } while (!returned(x,start));
    if (int(b.size())!=period) throw std::runtime_error("early return");
    auto corr=[&](int lag) {
        Integer total=0;
        for (int i=0; i<period; ++i) total+=b[i]*b[(i+lag)%period];
        return total;
    };
    const auto site=corr(4)-2*corr(6)+corr(8);
    const auto link=corr(1)-2*corr(2)+corr(3);
    if (site!=q0 || link!=qhalf) throw std::runtime_error("quadratic form");
    std::cout<<label<<','<<period;
    for (int k : {1,2,3,4,6,8}) std::cout<<','<<corr(k);
    std::cout<<','<<site<<','<<link<<'\n';
}
int main() {
    std::cout<<"orbit,P,PC1,PC2,PC3,PC4,PC6,PC8,PQ0,PQhalf\n";
    check('X',"111121221121222212112212",3500,-1652,-2740);
    check('Z',"111212122111222121211222",8139414,-697720,-2712302);
}
