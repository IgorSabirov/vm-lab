// C++17. Work with literal +/-1 signs. No calls to the bit-mask implementation.
#include <array>
#include <cassert>
#include <iostream>
#include <map>
#include <set>
using namespace std;
using Site=array<int,4>;
using X=array<Site,6>;
int n;
X step(const X& x) {
    X y{};
    for(int i=0;i<n;++i){
        auto [a,b,c,d]=x[i];
        if(a!=b && a==d && b==c) swap(a,b);
        y[i][2]=a; y[i][3]=b;
        y[(i+1)%n][0]=c; y[(i+n-1)%n][1]=d;
    }
    return y;
}
bool asymmetric(const X &x){
    for(int k=1;k<n;++k)for(int s:{1,-1}){
        bool match=true;
        for(int i=0;i<n && match;i++)for(int j=0;j<4;j++)
            if(x[i][j]!=s*x[(i+k)%n][j])match=false;
        if(match)return false;
    }
    return true;
}
int label(X x){
    set<X> seen;
    while(seen.insert(x).second){
        X y=step(x);
        if(y==x){
            int hits=0,v=-1;
            for(int i=0;i<n;++i){
                auto [a,b,c,d]=x[i];
                if(a!=b && c==b && d==a){++hits;if(a==1)v=i;}
            }
            if(hits!=2)return -1;
            assert(v>=0);
            for(int i=0;i<n;i++)for(int j=0;j<4;j++)assert(x[i][j]==-x[(i+n/2)%n][j]);
            return v;
        }
        x=y;
    }
    return -1;
}
map<pair<int,int>,int> counts[2];
void enumerate(X& x,int p,int plus){
    if(plus<0 || plus>4*n-p)return;
    if(p==4*n){
        X z=x;swap(z[0][2],z[0][3]);
        auto pair=make_pair(label(x),label(z));
        counts[0][pair]++;
        if(asymmetric(x)&&asymmetric(z))counts[1][pair]++;
        return;
    }
    for(int s:{1,-1}){x[p/4][p%4]=s;enumerate(x,p+1,plus-(s>0));}
}
int main(){
    cout<<"n,subset,base_target,seed_target,count\n";
    for(n=4;n<=6;n+=2){
        X x{};x[0]={1,-1,1,-1};
        enumerate(x,4,2*(n-1));
        for(int k=0;k<2;k++){
            for(auto [pair,count]:counts[k])
                cout<<n<<","<<(k?"base_E_asym":"all")<<","<<pair.first<<","<<pair.second<<","<<count<<"\n";
            counts[k].clear();
        }
    }
}
