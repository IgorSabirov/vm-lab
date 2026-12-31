#include <algorithm>
#include <vector>
#include <array>
using namespace std;
// No target passed into propagation. cost propagates at most once per frame.
extern "C" int solve(int L,int T,int R,int K,int H,const int* lines,const int* keys,
        const int* frames,const int* ptr,const int* idx,int* costs,int* tree,int* log,int cap){
    const int INF=999999;
    vector<int>w(H,INF),p(H,-1),prior(L,-1),used;
    int n=0;
    for(int t=0;t<T;t++){
        used.clear();copy(tree,tree+L,prior.begin());
        for(int z=ptr[t];z<ptr[t+1];++z){
            int j=idx[z];if(j<0||j>=R)return -2;
            int i=lines[j];if(i<0||i>=L)return -3;
            if(costs[i]>=INF)continue;
            for(int u=0;u<K;++u){
                int h=keys[j*K+u];if(h>=H||h<0)return -4;
                if(w[h]>costs[i]){
                    if(w[h]==INF)used.push_back(h);
                    w[h]=costs[i];p[h]=i;
                }
            }
        }
        for(int z=ptr[t];z<ptr[t+1];++z){
            int j=idx[z],i=lines[j],best=costs[i],a=-1;
            for(int u=0;u<K;++u){
                int h=keys[j*K+u];
                if(w[h]+1<best){best=w[h]+1;a=p[h];}
            }
            if(a>=0){
                if(n>=cap)return -1;
                log[4*n]=frames[t];log[4*n+1]=a;log[4*n+2]=i;log[4*n+3]=prior[a];
                tree[i]=n++;costs[i]=best;
            }
        }
        for(int h:used)w[h]=INF;
    }
    return n;
}
