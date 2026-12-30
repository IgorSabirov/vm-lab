// Ring primitives from Rhythm_906/transfer/report.cpp. Passive carrier labels.
#include <array>
#include <cassert>
#include <algorithm>
#include <iostream>
#include <string>
#include <vector>
using namespace std;

int A(int x) { return (x&1)+((x&4)>>1); }
int B(int x) { return A(x>>1); }

struct Cell{int s,a,b;};
using Ring=vector<Cell>;
void inter(Ring &x,Ring &z){
    z.clear();int n=x.size();
    int start=((x.back().s==1&&x[0].s==2)||(x.back().s==8&&x[0].s==4))?n-1:0;
    for(int j=0;j<n;j++){
        Cell q=x[(j+start)%n],r=x[(j+start+1)%n];
        if(q.s==3){z.push_back({1,q.a,-1});z.push_back({2,-1,q.b});}
        else if(q.s==12){z.push_back({8,-1,q.b});z.push_back({4,q.a,-1});}
        else if(q.s==1&&r.s==2){z.push_back({3,q.a,r.b});j++;}
        else if(q.s==8&&r.s==4){z.push_back({12,r.a,q.b});j++;}
        else z.push_back(q);
    }
}
void transport(Ring &x,Ring &z,int sign){
    z.clear();int n=x.size();
    for(int i=0;i<n;i++){
        Cell v=x[i],u=x[(i+n+sign)%n];
        z.push_back({(u.s&5)|(v.s&10),u.a,v.b});
    }
}
string col(const Ring &x,int n){
    string a(n*2,'0');
    for(auto u:x){
        if(u.a>=0 && u.a%3==1)a[u.a/3]='0'+A(u.s);
        if(u.b>=0 && u.b%3==1)a[n+u.b/3]='0'+B(u.s);
    }
    assert(a.find('0')==string::npos); return a;
}
int layer[2][16],digits[10];
int H(const Ring& z){
    const int n=z.size();int count=0;
    for(int i=0;i<n;i++){
        int m=z[i].s,a=A(m),b=B(m);
        if(!a||!b)continue;
        int y=z[(i+1)%n].s,r=B(y);
        if(!r)continue;
        int right;
        if(A(y)==r)right=z[(i+2)%n].s;
        else if(!A(y)&&A(z[(i+2)%n].s)==r&&!B(z[(i+2)%n].s))right=z[(i+3)%n].s;
        else continue;
        if(A(right)==b&&B(right)==a&&__builtin_popcount((1<<a)|(1<<b)|(1<<r))==2)count++;
    }
    return count;
}
string shift(string x,int t){
    for(char &v:x)v='1'+(v-'1'+t+48)%3;
    return x;
}
void evaluate(int d,int weight){
    Ring x,y;int k=0;string w;
    int ma=0,mb=0;
    for(int i=1;i<=d;i++){
        int z=array<int,7>{6,7,9,11,13,14,15}[digits[i]];
        w+="679BDEF"[digits[i]];
        for(int v:{0,9,z,6}){x.push_back({v,v?k:-1,v?k:-1});k+=v!=0;}
        ma|=1<<A(z);mb|=1<<B(z);
    }
    const bool R=bool(ma&mb&6);
    string initial=col(x,d);
    for(int s:{-1,1}){
        Ring u=x;
        int exit=0,first=0,h=0,excess=0,hit23=0,hit46=0,step2=0;
        string middle;
        for(int t=1;t<=46;t++){
            if(s>0){inter(u,y);transport(y,u,1);}
            for(auto &q:u)q.s=layer[s>0][q.s];
            if(s<0){transport(u,y,-1);inter(y,u);}
            if(t==1)h=H(u);
            if(t==(s==1?4:3))excess=int(u.size())-4*d;
            if(t<=3*d && !exit && int(u.size())!=d*((48+s*t)%3==2?3:4))exit=s*t;
            if(t==23){
                middle=col(u,d);hit23=shift(initial,t*s)==middle;
            }
            if(t>23 && !first && hit23 && exit && col(u,d)!=shift(initial,t*s))first=t*s;
            if(t==46){
                string end=col(u,d);
                hit46=end==shift(initial,t*s);
                step2=end==shift(middle,23*s);
            }
        }
        cout<<w<<','<<weight<<','<<s<<','<<R<<','<<h<<','<<excess<<','<<exit<<','<<hit23<<','<<hit46<<','<<step2<<','<<first<<'\n';
    }
}
void necklaces(int d,int t,int p){
    if(t>d){if(d%p==0)evaluate(d,p);return;}
    digits[t]=digits[t-p];necklaces(d,t+1,p);
    for(int i=digits[t-p]+1;i<7;i++){digits[t]=i;necklaces(d,t+1,t);}
}
int main(){
    ios_base::sync_with_stdio(false);
    for(int m=0;m<16;m++){
        int v=(m>>2)|((m&3)<<2);
        if((m&5)&&(m&10))v^=m&12;
        layer[1][m]=v;layer[0][v]=m;
    }
    cout<<"z,weight,sign,R_conflict,H,excess,exit,phase23,phase46,second23,first_miss\n";
    for(int d=2;d<=8;d++){necklaces(d,1,1);cout.flush();cerr<<"d="<<d<<" complete\n";}
    return 0;
}
