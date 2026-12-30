// Native G on an ordered pair of trits, with passive tags for audits only.
// No detector or diagnostic is ever an input to any of I, Q, L.
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>
#include <map>
#include <algorithm>
#include <omp.h>
using namespace std;
using u=uint8_t;
using num=long long;
const int W=256,T=49;
struct C { u a,b,i,j; };
struct Ring {
    int n; C c[W];
    inline void put(C z){assert(n<W);c[n++]=z;}
    void copy(const Ring& r){n=r.n;copy_n(r.c,n,c);}
};
namespace law {
inline int pairtype(const C& l,const C& r){
    if(l.a==1&&!l.b&&!r.a&&r.b==1)return 1;
    if(l.b==2&&!l.a&&!r.b&&r.a==2)return 2;
    return 0;
}
inline bool split(const C& q){return q.a==q.b&&(q.a==1||q.a==2);}
void I(Ring& x){
    Ring y;y.n=0;
    int n=x.n,start=pairtype(x.c[n-1],x.c[0])?n-1:0;
    for(int h=0;h<n;h++){
        int i=h+start;if(i>=n)i-=n;
        C p=x.c[i],q=x.c[(i+1==n)?0:i+1];
        if(split(p)){
            C a{p.a,0,p.i,0},b{0,p.b,0,p.j};
            if(p.a==1){y.put(a);y.put(b);}else{y.put(b);y.put(a);}
        }else{
            int m=pairtype(p,q);
            if(m==1){y.put({1,1,p.i,q.j});h++;}
            else if(m==2){y.put({2,2,q.i,p.j});h++;}
            else y.put(p);
        }
    }
    x.copy(y);
}
void Q(Ring& x,int s){
    C end=s==1?x.c[0]:x.c[x.n-1];
    int off=s==1?0:x.n-1;
    for(int k=0;k<x.n;k++){
        int i=off+s*k;
        C p=k==x.n-1?end:x.c[i+s];
        x.c[i].a=p.a; x.c[i].i=p.i;
    }
}
void L(Ring& x,int s){
    static const u free[]={0,2,1,3},plus[]={0,2,3,1},minus[]={0,3,1,2};
    for(int i=0;i<x.n;i++){
        C& p=x.c[i];auto f=p.a&&p.b?(s==1?plus:minus):free;
        p.a=f[p.a];p.b=f[p.b];
    }
}
void sub(Ring& z,int s,int h){
    if(h==1)Q(z,s);
    else if(h==(s==1?0:2)) I(z);
    else L(z,s);
}
}
u A(int v){return (v&1)+((v>>1)&2);}
u B(int v){return ((v>>1)&1)+((v>>2)&2);}
Ring start(const string& w){
    Ring z;z.n=0;
    int k=0;
    for(char x:w){
        int m=x<='9'?x-'0':x-'A'+10;
        z.put({0,0,0,0});
        for(int v:{9,m,6}){
            ++k; z.put({A(v),B(v),u(k),u(3*w.size()+k)});
        }
    }
    return z;
}
bool samepath(const Ring& x,const Ring& y){
    if(x.n!=y.n)return false;
    for(int i=0;i<x.n;i++)if(x.c[i].i!=y.c[i].i||x.c[i].j!=y.c[i].j)return false;
    return true;
}
int firstpred(const Ring& a,int d,int s){
    for(int j=1;j<d;j++)for(int i=0;i<d;i++){
        auto v=a.c[4*((i+s*j+d)%d)+2].a;
        if(v!=3&&v==a.c[4*i+2].b)return 3*j+(s==1);
    }
    return 0;
}
void neutral(Ring& x,u tag){
    int n=0;
    for(int i=0;i<x.n;i++){
        auto &p=x.c[i];
        if(p.i==tag){p.a=3;n++;}
        if(p.j==tag){p.b=3;n++;}
    }
    assert(n==1);
}
u color(const Ring& x,u k){
    for(int i=0;i<x.n;i++){
        C p=x.c[i];if(p.i==k)return p.a;if(p.j==k)return p.b;
    }
    abort();
}
struct Log{
    num classes=0,words=0,exits=0,conflicts=0,delayed=0,events=0,prior=0,total=0,priorQ=0;
    map<array<int,6>,num> hist;
    map<array<int,8>,num> post;
    map<array<int,3>,num> schedule;
};
using Four=array<Ring,4>;
void fourcols(const Four& x,u col[4][T]){
    for(int k=0;k<4;k++)for(int i=0;i<x[k].n;i++){
        C p=x[k].c[i];col[k][p.i]=p.a;col[k][p.j]=p.b;
    }
}
inline bool exact(u v[4][T],int i){return v[0][i]!=v[1][i]&&v[1][i]==v[2][i]&&v[1][i]==v[3][i];}
void checksep(const Four& x,int a,int b){
    for(int k=1;k<4;k++)assert(samepath(x[0],x[k]));
    for(int i=0;i<x[0].n;i++){
        C p=x[0].c[i],q=x[1].c[i],r=x[2].c[i],t=x[3].c[i];
        assert(p.a==r.a&&q.a==t.a&&p.b==q.b&&r.b==t.b);
        assert((p.a!=q.a)==(p.i==a));
        assert((p.b!=r.b)==(p.j==b));
    }
}
bool targetSplit(const Ring& x,int a,int b){
    for(int i=0;i<x.n;i++)if(x.c[i].i==a&&x.c[i].j==b)return law::split(x.c[i]);
    return false;
}
// Compare 4 genuine trajectories. Only inputs are varied, never a continuation.
// Record the first third-party bit, and later native split/merge using such a port.
void audit(const Ring& init,int d,int s,int tau,C event,Log& log,int mult,int nsplit){
    int a=event.i,b=event.j;
    assert(a%3==2&&b%3==2&&color(init,a)==event.a&&color(init,b)==event.b);
    Four x;
    for(auto& y:x)y.copy(init);
    neutral(x[1],a);neutral(x[2],b);neutral(x[3],a);neutral(x[3],b);
    int armed=0,first=-1,read=-1,firstCount=0,firstRead=0,ever=0;
    u last[T]={},v[4][T],pioneers[T]={};
    int any=-1,anyMode=0,twin=-1,countFirstReads=0,firstDiff=-1,trueCol=-1,baseCol=-1;
    const int ih=s>0?0:2;
    for(int t=1;t<=tau+6;t++){
        for(int h=0;h<3;h++){
            if(t<tau||(t==tau&&h<=ih)){
                checksep(x,a,b);log.prior+=mult;
                if(h==ih){
                    for(int k=0;k<4;k++)assert(targetSplit(x[k],a,b)==(t==tau&&k==0));
                }
            }
            if(t>tau&&h==ih){
                fourcols(x,v);
                const auto& y=x[0];
                int modeAll=0,cnt=0;
                auto active=[&](int i, int m){
                    if(!i||i==a||i==b||!exact(v,i))return false;
                    modeAll|=m;cnt++;
                    if(pioneers[i]&&twin<0)twin=t-tau;
                    return bool(last[i]);
                };
                int mode=0;
                for(int i=0;i<y.n;i++){
                    C p=y.c[i],q=y.c[(i+1)%y.n];
                    if(law::split(p)&&(active(p.i,1)|active(p.j,1)))mode|=1;
                    if(law::pairtype(p,q)&&(active(p.i,2)|active(p.j,2)|active(q.i,2)|active(q.j,2)))mode|=2;
                }
                if(mode&&read<0){read=t-tau;firstRead=mode;}
                if(modeAll&&any<0){any=t-tau;anyMode=modeAll;countFirstReads=cnt;}
            }
            for(auto& y:x)law::sub(y,s,h);
            if(h==1&&t<=tau-(s>0)){
                for(int i=0;i<x[0].n;i++)if(x[0].c[i].i==a&&x[0].c[i].j==b){
                    assert(t==tau-(s>0));armed++;
                    assert(x[0].c[i].a==x[0].c[i].b);
                    assert(x[0].c[i].a==(s>0?(event.a==1?3:1):event.a));
                }
            }
            if(t==tau&&h==ih){
                assert(x[0].n==4*d+nsplit);
                for(int k=1;k<4;k++)assert(x[k].n==x[0].n-1);
            }
        }
        if(t>=tau){
            fourcols(x,v);
            int count=0;
            for(int i=1;i<=6*d;i++){
                last[i]=(i!=a&&i!=b&&exact(v,i));
                count+=last[i];
            }
            if(count&&first<0){
                first=t-tau;firstCount=count;
                for(int i=1;i<=6*d;i++)if(last[i]){
                    pioneers[i]=1;
                    if(trueCol<0){trueCol=v[0][i];baseCol=v[1][i];}
                    else assert(trueCol==v[0][i]&&baseCol==v[1][i]);
                }
            }
            if(firstDiff<0 && (v[0][a]!=v[2][a]||v[1][a]!=v[3][a]||v[0][b]!=v[1][b]||v[2][b]!=v[3][b]))firstDiff=t-tau;
            if(count)ever=1;
            
        }
    }
    assert(armed==1&&(!ever||first>=0));
    log.post[{event.a,any,anyMode,twin,countFirstReads,firstDiff,trueCol,baseCol}]+=mult;
    log.events+=mult;log.priorQ+=mult*armed;
    log.hist[{event.a,nsplit,first,firstCount,read,firstRead}]+=mult;
}
vector<Ring> reference_path[9][2];
void evaluate(const string& w,int mult,int s,Log& log){
    int d=w.size(),ih=s==1?0:2;
    Ring init=start(w),x;x.copy(init);
    log.words+=mult;log.classes++;
    const auto& reference=reference_path[d][s==1];
    int pred=firstpred(init,d,s);
    log.conflicts+=mult*(pred!=0);
    for(int t=1;t<=3*d;t++)for(int h=0;h<3;h++){
        Ring pre;
        if(h==ih)pre.copy(x);
        law::sub(x,s,h);
        const Ring& expected=reference[3*(t-1)+h];
        log.total+=mult;
        if(samepath(x,expected))continue;
        assert(t==pred&&h==ih&&x.n>expected.n&&expected.n==4*d);
        int nsplit=x.n-expected.n,actual=0;
        for(int i=0;i<pre.n;i++)if(law::split(pre.c[i])){
            actual++;
            audit(init,d,s,t,pre.c[i],log,mult,nsplit);
        }
        assert(actual==nsplit);
        log.exits+=mult;log.delayed+=mult*(t>3+(s==1));
        log.schedule[{t,nsplit,d}]+=mult;
        return;
    }
    assert(!pred&&init.n==x.n);int shift=0;while(shift<x.n&&x.c[shift].i!=init.c[1].i)shift++;assert(shift<x.n);shift=(shift+x.n-1)%x.n;rotate(x.c,x.c+shift,x.c+x.n);assert(samepath(init,x));
    for(int i=0;i<init.n;i++)assert(init.c[i].a==x.c[i].a&&init.c[i].b==x.c[i].b);
}
int ds[10];
vector<pair<string,int>> words;
void necklaces(int d,int t,int p){
    if(t>d){
        if(d%p==0){
            string w;for(int i=1;i<=d;i++)w+="679BDEF"[ds[i]];
            words.emplace_back(w,p);
        }
        return;
    }
    ds[t]=ds[t-p];necklaces(d,t+1,p);
    for(int i=ds[t-p]+1;i<7;i++){ds[t]=i;necklaces(d,t+1,t);}
}
int main(int argc,char** argv){
    if(argc!=2)return 2;
    int d=atoi(argv[1]);assert(d>=2&&d<=8);
    for(int s:{-1,1}){
        auto& r=reference_path[d][s==1];
        Ring z=start(string(d,'F'));r.resize(9*d);
        for(int k=0;k<9*d;k++){law::sub(z,s,k%3);r[k].copy(z);}
    }
    necklaces(d,1,1);
    for(int s:{-1,1}){
        vector<Log> pool(omp_get_max_threads());
        #pragma omp parallel for schedule(dynamic,192)
        for(size_t i=0;i<words.size();i++)evaluate(words[i].first,words[i].second,s,pool[omp_get_thread_num()]);
        Log tot;
        for(auto& q:pool){
            tot.classes+=q.classes;tot.words+=q.words;tot.exits+=q.exits;tot.conflicts+=q.conflicts;
            tot.delayed+=q.delayed;tot.events+=q.events;tot.prior+=q.prior;tot.total+=q.total;tot.priorQ+=q.priorQ;
            for(auto& kv:q.post)tot.post[kv.first]+=kv.second;
            for(auto& kv:q.hist)tot.hist[kv.first]+=kv.second;
            for(auto& kv:q.schedule)tot.schedule[kv.first]+=kv.second;
        }
        assert(tot.conflicts==tot.exits&&tot.events==tot.priorQ);
        cout<<"S,"<<d<<','<<s<<','<<tot.classes<<','<<tot.words<<','<<tot.exits<<','<<tot.delayed<<','<<tot.events<<','<<tot.prior<<','<<tot.total<<'\n';
        for(auto& [key,x]:tot.post){cout<<"U,"<<d<<','<<s;for(int a:key)cout<<','<<a;cout<<','<<x<<'\n';}
        for(auto& [key,x]:tot.hist){cout<<"P,"<<d<<','<<s;for(int a:key)cout<<','<<a;cout<<','<<x<<'\n';}
        for(auto& [key,x]:tot.schedule)cout<<"T,"<<d<<','<<s<<','<<key[0]*s<<','<<key[1]<<','<<x<<'\n';
    }
}
