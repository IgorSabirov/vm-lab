// One clock tick at a time. No skipping, event detection, or affine formulas.
// Seven A positions counted clockwise from the unique B. The tag order is
// set by the input word and persists through every step, including seam moves.
#include <array>
#include <cassert>
#include <iostream>
#include <string>

struct Ring {
    int n;
    std::array<int,7> a{};
    std::array<int,8> c{};
    explicit Ring(const std::string& word):n((int)word.size()){
        int b=-1,k=0;
        for(int j=0;j<n;++j){
            int m=std::stoi(word.substr(j,1),nullptr,16);
            if(m&5){
                assert(k<7);
                a[k]=j;
                c[k++]=(m&1)+((m&4)>>1);
            }
            if(m&10){
                assert(b==-1);
                b=j;
                c[7]=((m&2)>>1)+((m&8)>>2);
            }
        }
        assert(k==7&&b!=-1);
        for(int& u:a)u=(u+n-b)%n;
    }
    bool operator==(const Ring& r)const{return n==r.n&&a==r.a&&c==r.c;}
    void colours(int s){
        bool both=false;
        auto next=[s](int v,bool contact){
            if(contact)return s>0?(v==3?1:v+1):(v==1?3:v-1);
            return v==3?3:3-v;
        };
        for(int i=0;i<7;++i){
            both|=a[i]==0;
            c[i]=next(c[i],a[i]==0);
        }
        c[7]=next(c[7],both);
    }
    void stream(int s){
        for(int& u:a){
            u-=s;
            if(u<0)u+=n;
            if(u>=n)u-=n;
        }
    }
    void edit(){
        // A single B allows at most one edit. Colour 1 places A before B
        // at the seam. Colour 2 places A after B at index 1.
        int colour=c[7];
        if(colour==3)return;
        for(int i=0;i<7;++i)if(a[i]==0){
            if(c[i]==colour){
                if(colour==1)a[i]=n;
                else for(int& u:a)++u;
                ++n;
            }
            return;
        }
        int neighbour=colour==1?n-1:1;
        for(int i=0;i<7;++i)if(a[i]==neighbour&&c[i]==colour){
            if(colour==1)a[i]=0;
            else for(int& u:a)--u;
            --n;
            return;
        }
    }
    void step(int s){
        if(s<0){colours(-1);stream(-1);}
        edit();
        if(s>0){stream(1);colours(1);}
        assert(n>=7);
        for(int i=0;i<7;++i){
            assert(a[i]>=0&&a[i]<n);
            for(int j=0;j<i;++j)assert(a[j]!=a[i]);
        }
    }
    void report(int s,int t)const{
        // Conversion to the convention used by induct.start at observation only.
        Ring u=*this;
        if(s<0){u.colours(-1);u.stream(-1);}
        std::cout<<t<<" "<<u.n;
        for(int x:u.a)std::cout<<" "<<(s*x+u.n)%u.n;
        std::cout<<" 0";
        for(int v:u.c)std::cout<<" "<<v;
        std::cout<<"\n";
    }
};
int main(){
    std::ios::sync_with_stdio(false);
    std::string word;
    int s,m;
    while(std::cin>>word>>s>>m){
        assert((s==-1||s==1)&&m>0);
        Ring z(word);
        int t=0;
        for(int j=0;j<m;++j){
            int target;
            std::cin>>target;
            assert(std::cin&&target>=t);
            for(;t<target;++t){
                Ring prior=z;
                z.step(s);
                Ring test=z;
                test.step(-s);
                assert(prior==test);
            }
            z.report(s,t);
        }
    }
}
