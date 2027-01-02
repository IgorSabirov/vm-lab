// One output byte per numbered two-row word. Only the two neighbouring
// lengths are measured. No comparison flag is passed to the evolution.
#define main archived_main
#include "source/second.cc"
#undef main
#include <cassert>
#include <fstream>
#include <string>
int main() {
    build();
    for (int law : {0, 1}) for (int n : {2, 3}) {
        const std::string name = (law ? "G" : "S") + std::to_string(n) + ".bin";
        std::ofstream out(name, std::ios::binary);
        out.exceptions(std::ios::badbit | std::ios::failbit);
        const unsigned total = 1u << (8*n);
        for (unsigned code=0; code<total; ++code) {
            int g[3],w[3],u[32],v[32];
            for (int i=0; i<n; ++i) {
                g[i] = (code >> (8*i)) & 15;
                w[i] = (code >> (8*i+4)) & 15;
            }
            const int p = step(g,w,n,-1,law,u,v)-n;
            const int f = step(g,w,n,+1,law,u,v)-n;
            assert(-1<=p && p<=n && -1<=f && f<=n);
            out.put(static_cast<char>(((p+1)<<4)|(f+1)));
        }
        out.close();
        std::printf("%s %u\n",name.c_str(),total);
    }
    return 0;
}
