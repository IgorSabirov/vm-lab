#define LIB_RING
#include "report.cpp"
#include <cstdint>
struct Stats { int classes=0,words=0,stable=0,first=0,both=0,fail=0;string example; };
int digits[10];
int layer[2][16];
Stats counts[2][2];
void orbit(int n,int p){
    Ring x,y;int idx=0;string w;
    bool ua[4]={},ub[4]={};
    for(int i=1;i<=n;i++){
        int z=array<int,7>{6,7,9,11,13,14,15}[digits[i]];
        w+="679BDEF"[digits[i]];
        for(int v:{0,9,z,6}){x.push_back({v,v?idx:-1,v?idx:-1});idx+=v!=0;}
        ua[A(z)]=true;ub[B(z)]=true;
    }
    bool leave=(ua[1]&&ub[1])||(ua[2]&&ub[2]);
    string origin=col(x,n);
    for(int sign:{-1,1}){
        auto &v=counts[sign>0][leave];v.classes++;v.words+=p;
        Ring u=x;
        int exit=0;
        string expected=origin;
        for(int j=1;j<=46;j++){
            if(sign>0){inter(u,y);transport(y,u,1);}
            for(auto &q:u)q.s=layer[sign>0][q.s];
            if(sign<0){transport(u,y,-1);inter(y,u);}
            if(!exit && int(u.size())!=n*((48+sign*j)%3==2?3:4))exit=j;
            if(j%23==0){
                if(j==23)assert(bool(exit)==leave);
                for(auto &c:expected)c='1'+(c-'1'+23*sign+24)%3;
                bool ok=expected==col(u,n);
                if(j==23){if(!ok)break;v.first+=p;}
                if(j==46 && ok){v.both+=p;if(leave && v.example.empty())v.example=w;}
            }
        }
    }
}
void necklaces(int n,int t,int p){
    if(t>n){if(n%p==0)orbit(n,p);return;}
    digits[t]=digits[t-p];necklaces(n,t+1,p);
    for(int j=digits[t-p]+1;j<7;j++){digits[t]=j;necklaces(n,t+1,t);}
}
int main(){
    for(int m=0;m<16;m++){
        int next=(m>>2)|((m&3)<<2);
        if((m&5)&&(m&10))next^=m&12;
        layer[1][m]=next;layer[0][next]=m;
    }
    cout<<"d,sign,exit,classes,words,first_hit,both_hits,first_exception\n";
    for(int d=2;d<=8;d++){
        for(auto &a:counts)for(auto &c:a)c=Stats{};
        necklaces(d,1,1);
        for(int s:{0,1})for(int l:{0,1}){
            auto &q=counts[s][l];
            cout<<d<<','<<2*s-1<<','<<l<<','<<q.classes<<','<<q.words<<','<<q.first<<','<<q.both<<','<<q.example<<endl;
        }
    }
}
