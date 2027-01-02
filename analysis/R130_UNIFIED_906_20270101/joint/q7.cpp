// ABI of the inherited Druse_Q7_906 projection. Each row is a complex ket.
#include <string>
#include "q7_extended.hpp"
namespace {
thread_local std::string error;
using State = std::vector<double>;
using Load = std::array<double,6>;
}

extern "C" {
const char* q7_error(){ return error.c_str(); }
Engine* q7_make(int radius) {
    try { return new Engine(radius); }
    catch (const std::exception& e) { error=e.what(); return nullptr; }
}
void q7_destroy(Engine* e){ delete e; }
int q7_dim(const Engine* e){ return e->dim(); }
int q7_batch(const Engine* e, size_t count, double* x, double dt, const double* forces,
             int vary, double* obs) {
    try {
        State v(2*e->dim());
        Load f{};
        if (obs) std::fill_n(obs,7,0.);
        for (size_t j=0;j<count;++j,x+=v.size()) {
            if (std::all_of(x,x+v.size(),[](double a){return a==0.;})) continue;
            std::copy(x,x+v.size(),v.begin());
            if (obs) {
                const auto q=e->q(v);
                for (int k=0;k<6;++k)obs[k]+=q[k];
                obs[6]+=e->edge(v);
            } else {
                std::copy_n(forces+(vary?6*j:0),6,f.begin());
                e->step(v,f,dt);
                std::copy(v.begin(),v.end(),x);
            }
        }
        return 0;
    } catch (const std::exception& e) {error=e.what();return -1;}
}
}
