#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <functional>
#include <map>
#include <numeric>
#include <stdexcept>
#include <utility>
#include <vector>

// Projected Q7. The blocks follow direct.cpp. Inside each block the 35 masks
// are in ascending order. Amplitudes are interleaved pairs of doubles (Re,Im).
struct Engine {
private:
    using Vec=std::array<int,3>;
    using Ring=std::array<Vec,7>;
    using Occ=std::array<int,9>;
    using State=std::vector<double>;
    using Load=std::array<double,6>;
    struct Block {int g; Occ occ;};
    struct Pair {int a,b; double c;}; // offsets in doubles
    std::vector<Pair> links;
    std::array<std::vector<Pair>,6> forces;
    std::vector<double> energy;
    std::vector<int> boundary;
    std::array<int,128> wordIndex;
    static constexpr int W=35, stride=2*W;
    static int d2(const Vec& x,const Vec& y){
        int v=0;
        for(int i=0;i<3;++i)v+=(x[i]-y[i])*(x[i]-y[i]);
        return v;
    }
    static void shift(Ring& r) {
        const auto origin=r[0];
        for(auto& p:r)for(int k=0;k<3;k++)p[k]-=origin[k];
    }
    void check(const State& x) const {
        if(x.size()!=std::size_t(2*dim()))throw std::invalid_argument("Q7 state size");
    }
    // Real symmetric H applied separately to both quadratures.
    void action(const double* x,double* y,const Load& load) const {
        for(int t=0;t<int(energy.size());t++){
            const double e=energy[t];
            const int base=stride*t;
            for(int i=base;i<base+stride;++i)y[i]=e*x[i];
        }
        for(const auto& e:links){
            const int a=e.a,b=e.b;
            y[a]+=e.c*x[b]; y[a+1]+=e.c*x[b+1];
            y[b]+=e.c*x[a]; y[b+1]+=e.c*x[a+1];
        }
        for(int m=0;m<6;m++)if(load[m]!=0)for(const auto& e:forces[m]){
            double v=e.c*load[m];
            for(int i=0;i<stride;i++){
                y[e.a+i]+=v*x[e.b+i];
                y[e.b+i]+=v*x[e.a+i];
            }
        }
    }
public:
    explicit Engine(int radius) {
        if(radius<0||radius>6)throw std::invalid_argument("Q7 projection requires 0 <= radius <= 6");
        // positions.json[0].first_ring, without the reorientation of pairs.dat.
        const Ring initial={{{0,0,0},{1,-1,0},{1,0,-1},{0,1,-1},
                             {-1,1,0},{-1,0,1},{0,-1,1}}};
        std::vector<Ring> geo{initial};
        std::vector<int> depth{0};
        std::vector<std::vector<std::pair<int,int>>> moves;
        std::map<Ring,int> gid{{initial,0}};
        std::vector<Vec> directions;
        for(int x=-1;x<=1;x++)for(int y=-1;y<=1;y++)for(int z=-1;z<=1;z++)
            if(x*x+y*y+z*z==2)directions.push_back({x,y,z});
        for(int i=0;i<int(geo.size());i++){
            const auto r=geo[i];moves.emplace_back();
            for(int j=0;j<7;j++){
                const auto x=r[(j+6)%7],y=r[(j+1)%7];
                if(d2(x,y)!=2)continue;
                for(auto du:directions){
                    Vec u=x;
                    for(int k=0;k<3;++k)u[k]+=du[k];
                    if(d2(u,y)!=2||std::find(r.begin(),r.end(),u)!=r.end())continue;
                    Ring a=r;a[j]=u;shift(a);
                    auto it=gid.find(a);
                    if(it==gid.end()){
                        if(depth[i]>=radius)continue;
                        it=gid.emplace(a,int(geo.size())).first;
                        geo.push_back(a);depth.push_back(depth[i]+1);
                    }
                    moves[i].emplace_back(j,it->second);
                }
            }
        }
        std::vector<Block> blocks;
        std::map<std::pair<int,Occ>,int> index;
        for(int j=0;j<int(geo.size());j++){
            Occ occ{};
            std::function<void(int,int)> rec=[&](int k,int left){
                if(k==9){
                    int t=int(blocks.size());
                    index.emplace(std::make_pair(j,occ),t);
                    if(left==0)boundary.push_back(t*stride);
                    blocks.push_back({j,occ});
                    return;
                }
                for(int i=0;i<=left;i++){occ[k]=i;rec(k+1,left-i);}
            };
            rec(0,radius-depth[j]);
        }
        std::vector<int> words;wordIndex.fill(-1);
        for(int w=0;w<128;w++){
            int pop=0;for(int j=0;j<7;j++)pop+=w>>j&1;
            if(pop==3){wordIndex[w]=int(words.size());words.push_back(w);}
        }
        double freq[9]={1,1,1},C[7][6];
        for(int m=0;m<6;m++){
            long double t=2*std::acos(-1.L)*(m/2+1)/7;
            long double w=2*std::sin(t/2);
            freq[m+3]=double(w);
            auto phi=[&](int j){
                return (m%2?std::sin(t*j):std::cos(t*j))*std::sqrt(2.L/7);
            };
            for(int i=0;i<7;i++)C[i][m]=double((phi(i+1)-phi(i))/std::sqrt(2*w));
        }
        energy.resize(blocks.size());
        links.reserve(blocks.size()*W*10);
        for(int t=0;t<int(blocks.size());t++){
            const auto& b=blocks[t].occ;
            int g=blocks[t].g;
            const auto& r=geo[g];
            int plus[9];double ladder[9];
            for(int m=0;m<9;m++){
                energy[t]+=freq[m]*b[m];
                ladder[m]=std::sqrt(1.+b[m]);
                Occ next=b;next[m]++;
                auto it=index.find({g,next});
                plus[m]=(it==index.end()?-1:it->second);
                if(m>=3&&plus[m]>=0)
                    forces[m-3].push_back({t*stride,plus[m]*stride,ladder[m]});
            }
            for(int p=0;p<W;p++){
                int w=words[p],a=t*stride+2*p;
                for(int j=0;j<7;j++){
                    int l=(j+1)%7;
                    if(((w>>j)^(w>>l))&1){
                        int u=wordIndex[w^(1<<j)^(1<<l)];
                        if(p<u)links.push_back({a,t*stride+2*u,1.});
                        for(int m=3;m<9;m++)if(plus[m]>=0)
                            links.push_back({a,plus[m]*stride+2*u,.5*C[j][m-3]*ladder[m]});
                    }
                }
                for(auto jk:moves[g])if(jk.second>g&&((w>>jk.first)&1)){
                    auto it=index.find({jk.second,b});
                    if(it!=index.end())links.push_back({a,it->second*stride+2*p,.5});
                }
                for(int k=0;k<3;k++)if(plus[k]>=0){
                    int whole=0,active=0;
                    for(int l=0;l<7;l++){whole+=r[l][k];if((w>>l)&1)active+=r[l][k];}
                    if(7*active!=3*whole)
                        links.push_back({a,plus[k]*stride+2*p,(.5*active-(3./14)*whole)*ladder[k]});
                }
            }
        }
    }
    int dim() const {return W*int(energy.size());}
    State start(int wordMask) const {
        if(wordMask<0||wordMask>=128||wordIndex[wordMask]<0)
            throw std::invalid_argument("Q7 requires three occupied positions");
        State x(2*dim());x[2*wordIndex[wordMask]]=1;
        return x;
    }
    void step(State& x,const Load& load,double dt) const {
        check(x);
        if(dt==0)return;
        if(!std::isfinite(dt))throw std::invalid_argument("non-finite Q7 time");
        double maxload=0;
        for(double u:load){
            if(!std::isfinite(u))throw std::invalid_argument("non-finite Q7 load");
            maxload=std::max(maxload,std::abs(u));
        }
        if(std::abs(dt)*std::max(1.,maxload/2.)>0.100000000001){
            step(x,load,dt*.5);step(x,load,dt*.5);return;
        }
        // Forward Taylor recurrence, term[k] = (-i dt/k) H term[k-1].
        // Thread-local scratch belongs to this call only. No rescaling of x.
        thread_local State a,b;
        a=x;b.resize(x.size());
        const double threshold=1e-32*std::max(1e-260,norm(x));
        const int n=2*dim();
        for(int k=1;k<=40;k++){
            action(a.data(),b.data(),load);
            double f=dt/k,mag=0;
            for(int i=0;i<n;i+=2){
                const double re=f*b[i+1],im=-f*b[i];
                b[i]=re;b[i+1]=im;
                x[i]+=re;x[i+1]+=im;
                mag+=re*re+im*im;
            }
            if(mag<=threshold)return;
            a.swap(b);
        }
        throw std::runtime_error("Q7 Taylor series did not converge");
    }
    Load q(const State& x) const {
        check(x);Load values{};
        for(int m=0;m<6;m++)for(const auto& e:forces[m]){
            double s=0;
            for(int i=0;i<stride;i++)s+=x[e.a+i]*x[e.b+i];
            values[m]+=2.*e.c*s;
        }
        return values;
    }
    double norm(const State& x) const {
        check(x);
        long double total=0;
        for(int base=0;base<int(x.size());base+=stride){
            double s=0;
            for(int i=base;i<base+stride;i++)s+=x[i]*x[i];
            total+=s;
        }
        return double(total);
    }
    double edge(const State& x) const {
        check(x);
        long double total=0;
        for(int base:boundary){
            double s=0;
            for(int i=base;i<base+stride;i++)s+=x[i]*x[i];
            total+=s;
        }
        return double(total);
    }
};
