// Independent event census. Use passive tags and two port arrays per ring.
// A and B positions are lab coordinates. A moves left relative to B in G.
#include <iostream>
#include <vector>
#include <string>
#include <algorithm>
#include <cassert>
#include <cstdint>
using namespace std;
struct Cell {int8_t a=0,b=0;}; // id*4 + colour, zero for an empty port
int mask(Cell x){int a=x.a&3,b=x.b&3;return (a&1)+2*(b&1)+2*(a&2)+4*(b&2);}
bool join(int a,int b){return (a==1&&b==2)||(a==8&&b==4);}
void colour(vector<Cell>&x,int s){
    for(auto &c:x){
        bool both=c.a&&c.b;
        auto next=[&](int8_t &p) {
            int v=p&3;
            if(!v)return;
            int t=both?1+(v+2+s)%3:(v==3?3:3-v);
            p+=t-v;
        };
        next(c.a);next(c.b);
    }
}
void shift(vector<Cell>&x,int s){
    if(s==1){
        auto tmp=x[0].a;
        for(size_t i=0;i+1<x.size();i++)x[i].a=x[i+1].a;
        x.back().a=tmp;
    }else{
        auto tmp=x.back().a;
        for(int i=int(x.size())-1;i>0;i--)x[i].a=x[i-1].a;
        x[0].a=tmp;
    }
}
void exchange(vector<Cell>&x,vector<Cell>&y){
    y.clear();
    int n=x.size();
    int offset=join(mask(x[n-1]),mask(x[0]))?n-1:0;
    for(int i=0;i<n;i++){
        int j=(i+offset)%n;
        Cell c=x[j],d=x[(j+1)%n];int m=mask(c);
        if(m==3 || m==12){
            Cell a={c.a,0},b={0,c.b};
            y.push_back(m==3?a:b);y.push_back(m==3?b:a);
        }else if(join(m,mask(d))){
            assert(i+1<n);
            y.push_back({int8_t(c.a+d.a),int8_t(c.b+d.b)});i++;
        }else y.push_back(c);
    }
    x.swap(y);
}
void stats(string w,int s){
    vector<Cell>x,y;int p=0,q=0;
    for(char c:w){
        int m=c<='9'?c-'0':c-'A'+10;
        int a=(m&1)+((m&4)>>1),b=((m&2)>>1)+((m&8)>>2);
        x.push_back({int8_t(a?4*(p++)+a:0),int8_t(b?4*(q++)+b:0)});
    }
    int P=p*q;
    vector<int> prev(P,-1),last(P,-1);
    int pairs=0,e1=0,triples=0,e2=0,six=0,e16=0;
    for(int t=0;t<256;t++){
        if(s<0){colour(x,s);shift(x,s);}
        for(auto c:x)if(c.a&&c.b){
            int k=(c.a/4)*q+(c.b/4);
            if(last[k]>=0){pairs++;e1+=t-last[k]==P;e16+=t-last[k]==6;}
            if(prev[k]>=0){
                triples++;
                int d=t-2*last[k]+prev[k];e2+=d==P;six+=d==6;
            }
            prev[k]=last[k];last[k]=t;
        }
        exchange(x,y);
        if(s>0){shift(x,s);colour(x,s);}
    }
    cout<<w<<','<<s<<','<<P<<','<<x.size()<<','<<pairs<<','<<e1<<','<<e16<<','<<triples<<','<<e2<<','<<six<<'\n';
}
int main(){
    cout<<"word,sign,P,L256,intervals,D1_P,D1_6,triples,D2_P,D2_6\n";
    string word;
    while(cin>>word)for(int sign:{1,-1})stats(word,sign);
}
