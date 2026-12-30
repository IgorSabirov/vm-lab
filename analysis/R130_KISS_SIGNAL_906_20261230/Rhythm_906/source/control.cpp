// Exact observer control. Coordinates label carriers, not sites.
#include <array>
#include <cassert>
#include <algorithm>
#include <iostream>
#include <string>
#include <vector>
using namespace std;
using P=array<int,4>;
int A(int x) { return (x&1)+((x&4)>>1); }
int B(int x) { return A(x>>1); }
int m(int a,int b){return (a&1)+2*(a&2)+2*(b&1)+4*(b&2);}
struct Cell{int s,a,b;};
using Ring=vector<Cell>;
Ring init(int x,int y){
    Ring w;
    int i=0;
    for(int v:{0,9,x,6,0,9,y,6}){
        w.push_back({v,v?i:-1,v?i:-1}); i+=bool(v);
    }
    return w;
}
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
P read4(const Ring &x){
    P a{};
    for(Cell q:x){
        if(q.a==1 || q.a==4)a[q.a==4]=A(q.s);
        if(q.b==1 || q.b==4)a[2+(q.b==4)]=B(q.s);
    }
    for(int i:a)assert(i!=0);
    return a;
}
string text(P p){return to_string(100*p[1]+10*p[2]+p[3]);}
#ifndef REUSE_RING
int main(){
    P p{0,1,2,3},c{0,2,3,1}; vector<P> all;
    do {all.push_back(p);}while(next_permutation(p.begin()+1,p.end()));
    cout<<"free_A,free_B,hit_A,hit_B,t,own_inputs,own_colours,reference_inputs,unchanged_central_inputs,own_A1,own_A4,own_B1,own_B4,first_fail\n";
    for(P sa:all)for(P sb:all)for(P ca:all)for(P cb:all){
        int fw[16],bw[16];
        for(int v=0;v<16;v++){
            int a=A(v),b=B(v);
            fw[v]=m((b?ca:sa)[a],(a?cb:sb)[b]);bw[fw[v]]=v;
        }
        for(int sign:{-1,1}){
            int own=0,bits=0,goal=0,fixed=0;P tags{};string fail;
            for(char ix:string("679BDEF"))for(char iy:string("679BDEF")){
                auto hex=[](char e){return e<='9'?e-'0':e-'A'+10;};
                Ring w=init(hex(ix),hex(iy)),z;P before=read4(w);
                for(int t=0;t<23;t++){
                    if(sign==-1){
                        for(Cell &q:w)q.s=bw[q.s];
                        transport(w,z,-1);inter(z,w);
                    }else{
                        inter(w,z);transport(z,w,1);
                        for(Cell &q:w)q.s=fw[q.s];
                    }
                }
                P out=read4(w);bool ok=true,match=true;
                for(int j=0;j<4;j++){
                    bool same=out[j]==(j<2?ca:cb)[before[j]];
                    ok&=same;bits+=same;tags[j]+=same;
                    match&=out[j]==c[before[j]];
                }
                if(!ok && fail.empty())fail=string(1,ix)+iy;
                own+=ok;goal+=match;fixed+=(out==before);
            }
            cout<<text(sa)<<','<<text(sb)<<','<<text(ca)<<','<<text(cb)<<','<<23*sign<<','<<own<<','<<bits<<','<<goal<<','<<fixed;
            for(int j:tags)cout<<','<<j;
            cout<<','<<fail<<'\n';
        }
    }
}
#endif
