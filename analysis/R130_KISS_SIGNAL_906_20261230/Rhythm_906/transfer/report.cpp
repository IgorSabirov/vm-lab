// Exact observer control. Coordinates label carriers, not sites.
#include <array>
#include <cassert>
#include <algorithm>
#include <iostream>
#include <string>
#include <vector>
using namespace std;

int A(int x) { return (x&1)+((x&4)>>1); }
int B(int x) { return A(x>>1); }
int m(int a,int b){return (a&1)+2*(a&2)+2*(b&1)+4*(b&2);}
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
void one(const string& w){
    Ring init;
    int n=w.size(),i=0;
    for(char ch:w){
        for(int s:{0,9,(int)(ch<='9'?ch-'0':ch-'A'+10),6}){
            init.push_back({s,s?i:-1,s?i:-1});i+=s!=0;
        }
    }
    for(int sign:{-1,1}){
        Ring x=init,y;
        string a=col(x,n); int first=0;
        cout<<w<<','<<sign<<','<<a;
        for(int t=1;t<=46;t++){
            if(sign==1){inter(x,y);transport(y,x,1);}
            for(Cell &q:x){
                int u=A(q.s),v=B(q.s);
                auto f=[&](int s){return !s?0:u&&v?(s+sign+2)%3+1:s==3?3:3-s;};
                q.s=m(f(u),f(v));
            }
            if(sign==-1){transport(x,y,-1);inter(y,x);}
            if(!first && int(x.size())!=n*((sign*t+48)%3==2?3:4))first=sign*t;
            if(t%23==0)cout<<','<<col(x,n)<<','<<x.size();
        }
        cout<<','<<first<<'\n';
    }
}
void rec(string s,int d){
    if(int(s.size())==d)one(s);else for(char x:string("679BDEF"))rec(s+x,d);
}
#ifndef LIB_RING
int main(){
    cout<<"z,sign,initial,at23,len23,at46,len46,exit\n";
    for(int n=2;n<=5;n++)rec("",n);
}
#endif
