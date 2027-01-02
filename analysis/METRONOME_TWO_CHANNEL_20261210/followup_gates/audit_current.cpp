// Count the same pre-transition state and same next-step event in every cell.
// Reconstruct both degrees from geometry. No degree or hazard table is input.
#define main previous_main
#include "src/r130_base.cpp"
#undef main
#include <map>
#include <tuple>

int main() {
    using Counts = std::pair<int, int>;
    std::map<std::tuple<int,int,int>, Counts> table;
    for (int word=0; word<65536; ++word) {
        Ring ring={{{0,0,0},word>>12},{{1,1,0},(word>>8)&15},
                   {{1,0,1},(word>>4)&15},{{0,1,1},word&15}};
        const int p0=indegree(Q(ring,0,true),FREE);
        for (int t=0; t<50; ++t) {
            const int current=indegree(Q(ring,t%2,true),FREE);
            const auto next=choices(ring,FREE);
            auto &cell=table[{t,current,p0}];
            ++cell.first;
            if (next.empty()) { ++cell.second; break; }
            ring=Q(next.front(),t%2);
        }
    }
    std::ofstream out("results/current_replay.csv");
    out<<"t,current_P,initial_P,at_risk,fail_next\n";
    for (const auto &[key,count]:table) {
        auto [t,p,p0]=key;
        out<<t<<','<<p<<','<<p0<<','<<count.first<<','<<count.second<<'\n';
    }
    return !out;
}
