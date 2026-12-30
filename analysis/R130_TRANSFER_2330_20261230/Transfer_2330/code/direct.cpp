// g++ -O3 -std=c++17 -o direct direct.cpp
// ./direct HEXWORD [maximum_log2_time [output_prefix]]
// Optional prefix writes one file per direction of changes in length.
// Fits use observations at integer times. No sampling, weighting or smoothing.
#include <array>
#include <vector>
#include <iostream>
#include <fstream>
#include <stdexcept>
#include <algorithm>
#include <string>
#include <cmath>
#include <iomanip>
#include <cstdint>

using namespace std;
using Site=uint8_t;
using Ring=vector<Site>;

int a(int m) { return (m&1) + 2*((m>>2)&1); }
int b(int m) { return ((m>>1)&1) + 2*((m>>3)&1); }
int site(int A,int B) { return (A&1)+2*(B&1)+4*(A>>1)+8*(B>>1); }
int local(int m,bool inverse) {
    int x=a(m), y=b(m);
    const int alone[]={0,2,1,3};
    const int paired[]={0,2,3,1};
    const int back[]={0,3,1,2};
    const int* rule=x*y==0 ? alone : inverse ? back : paired;
    return site(rule[x],rule[y]);
}

struct Engine {
    Site f[16][16], r[16][16];
    Ring mid;
    Engine(){
        for(int i=0;i<16;i++)for(int j=0;j<16;j++) {
            f[i][j]=local(site(a(j),b(i)),false);
            r[i][j]=site(a(local(i,true)),b(local(j,true)));
        }
    }
    static int merge(int x, int y){
        return x==1 && y==2 ? 3 : x==8 && y==4 ? 12 : 0;
    }
    static void interchange(const Ring& v,Ring& w){
        // Deal with the possible wraparound pair separately.
        size_t n=v.size();
        int seam=merge(v.back(),v.front());
        w.clear();
        if(seam) w.push_back(seam);
        for(size_t i=!!seam,end=n-!!seam;i<end;++i) {
            int x=v[i];
            if(x==3){ w.push_back(1); w.push_back(2); }
            else if(x==12){ w.push_back(8); w.push_back(4); }
            else if((x==1||x==8) && i+1<end && merge(x,v[i+1])) {
                w.push_back(merge(x,v[i+1])); ++i;
            }else w.push_back(x);
        }
    }
    void advance(Ring& v,bool inverse) {
        if(!inverse) {
            interchange(v,mid);
            size_t n=mid.size();
            v.resize(n);
            for(size_t i=0;i<n-1;i++) v[i]=f[mid[i]][mid[i+1]];
            v[n-1]=f[mid[n-1]][mid[0]];
        } else {
            size_t n=v.size();
            mid.resize(n);
            mid[0]=r[v[n-1]][v[0]];
            for(size_t i=1;i<n;i++)mid[i]=r[v[i-1]][v[i]];
            interchange(mid,v);
        }
    }
};
string display(const Ring& v) {
    string w;
    for(auto m:v) w+="0123456789ABCDEF"[m];
    return w;
}
bool same(const Ring& v,const Ring& w) {
    if(v.size()!=w.size())return false;
    string s=display(v);
    return (s+s).find(display(w))!=string::npos;
}
pair<size_t,size_t> ports(const Ring& v) {
    size_t x=0,y=0;
    for(auto m:v){x+=!!a(m);y+=!!b(m);}
    return {x,y};
}
struct Stats {
    long double n=0,x=0,y=0,xx=0,yy=0,xy=0;
    void add(long double t,long double u) {
        long double z=u*u;
        n++; x+=t;y+=z;xx+=t*t;yy+=z*z;xy+=t*z;
    }
    Stats operator-(const Stats& o)const{
        return {n-o.n,x-o.x,y-o.y,xx-o.xx,yy-o.yy,xy-o.xy};
    }
    void print(string direction,string window,int e,uint64_t start,size_t len)const{
        long double sxy=n*xy-x*y,sxx=n*xx-x*x,syy=n*yy-y*y;
        long double slope=sxy/sxx;
        cout<<direction<<','<<window<<','<<e<<','<<start<<','<<(1ULL<<e)<<','
            <<len<<','<<setprecision(14)<<slope/2<<','<<(y-slope*x)/n<<','
            <<(syy>0 ? (sxy*sxy)/(sxx*syy) : NAN)<<'\n';
    }
};
void run(Ring v,bool inverse,int power,string prefix) {
    string direction=inverse?"reverse":"forward";
    ofstream log;
    if(!prefix.empty()){
        log.open(prefix+"_"+direction+".csv");
        if(!log) throw runtime_error("Cannot write change log");
        log<<"t,u\n0,"<<v.size()<<"\n";
    }
    Engine rule;
    Stats full;
    auto count=ports(v);
    vector<Stats> at(power+1);
    full.add(0,v.size());
    cerr<<direction<<" first words (arbitrary origin) "<<display(v);
    unsigned long long checked=0;
    for(uint64_t t=1;t<=(1ULL<<power);++t) {
        bool check=t<=4096 || (t&(t-1))==0;
        Ring previous;
        if(check) previous=v;
        size_t last=v.size();
        rule.advance(v,inverse);
        if(t<=8) cerr<<" "<<display(v);
        if(check){
            auto q=v;
            rule.advance(q,!inverse);
            if(!same(q,previous)||ports(v)!=count)
                throw runtime_error("Reversibility or occupancy failed at t="+to_string(t));
            ++checked;
        }
        if(last!=v.size()&&log.is_open())log<<t<<','<<v.size()<<"\n";
        full.add(t,v.size());
        if((t&(t-1))==0) {
            int e=__builtin_ctzll(t);
            at[e]=full;
            if(e>=2 && e%2==0) {
                full.print(direction,"all",e,0,v.size());
                (full-at[e-1]).print(direction,"half",e,(1ULL<<(e-1))+1,v.size());
                (full-at[e-2]).print(direction,"quarter",e,(1ULL<<(e-2))+1,v.size());
            }
        }
    }
    cerr<<"\n"<<direction<<" roundtrips passed "<<checked<<"\n";
}
int main(int argc,char** argv){
    if(argc<2 || argc>4){cerr<<"Usage: ./direct HEXWORD [maximum_log2_time [output_prefix]]\n";return 2;}
    Ring v;
    string chars="0123456789ABCDEF";
    for(unsigned char h:string(argv[1])){
        auto i=chars.find(toupper(h));
        if(i==string::npos)throw invalid_argument("Invalid hex digit");
        v.push_back(i);
    }
    int power=argc>2 ? stoi(argv[2]) : 20;
    string prefix=argc>3 ? argv[3] : "";
    if(v.empty()||power<2||power>62)throw invalid_argument("Need nonempty hex word and exponent 2..62");
    cout<<"direction,window,log2_T,first_t,last_t,u_last,slope_half,u2_intercept,R_squared\n";
    for (bool inverse:{false,true}) run(v,inverse,power,prefix);
}
