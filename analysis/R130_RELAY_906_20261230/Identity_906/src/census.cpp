#include "model.h"
struct Input{
 string word;int n,p=0; int ga,gb;
 unsigned char d[128],y[128],e[128];
};
const int H=64;
struct Counts{
 long n=0,c=0,unique=0,geom=0,namb=0,period=0;
};
int main(){
 vector<Input> rows;vector<int> lens;
 for(int n=3;n<=6;n++){
   for(int i=1;i<n;i++)for(int j=i+1;j<n;j++)for(int k=0;k<n;k++)for(int l=k+1;l<n;l++)for(int m=l+1;m<n;m++){
     for(int t=0;t<729;t++){
       State z;z.n=n;fill(z.x,z.x+n,State::V{0,0});int v=t;
       auto c=[&](){int r=v%3;v/=3;return r+1;};
       z.x[0].a=c();z.x[i].a=4+c();z.x[j].a=8+c();z.x[k].b=c();z.x[l].b=4+c();z.x[m].b=8+c();
       Input r;r.n=n;r.ga=1+(1<<i)+(1<<j);r.gb=(1<<k)+(1<<l)+(1<<m);
       r.word=z.word();
       for(int s:{1,-1}){
        State x;x.n=n;copy(z.x,z.x+n,x.x);
        for(int u=0;u<H;u++){
           int N=x.n;
           auto a=x.step(s);
           if(s==1&&!r.p&&x.same(z))r.p=u+1;
           if(s<0&&u+1==r.p)assert(x.same(z));
           int pos=2*u+(s<0);r.d[pos]=3+s*(x.n-N);r.y[pos]=(a.y>>2)&1;r.e[pos]=(a.e>>2)&1;
        }
       }
       rows.push_back(move(r));
     }
   }
   lens.push_back(rows.size());
 }
 ofstream obs("out/census.csv"),wit("out/candidates.csv");
 obs<<"channels,ray,h,starts,classes,full,positions,length,ambiguous_without_return_64\n";
 wit<<"channels,word1,word2,unknowns,size\n";
 for(int mode:{7,6,5,3,4,2,1}){
   string q=(mode&4?"D"s:"")+(mode&2?"Y"s:"")+(mode&1?"E"s:"");
   for(int s:{0,1,-1}){
     vector<pair<string,int>> a;
     for(int i=0;i<(int)rows.size();i++){
       auto&r=rows[i];string key;
       for(int j=0;j<2*H;j++){
        if((s==1&&j%2)||(s==-1&&j%2==0))continue;
        key.push_back((mode&4?4*r.d[j]:0)+(mode&2?2*r.y[j]:0)+(mode&1?r.e[j]:0));
       }
       a.emplace_back(move(key),i);
     }
     sort(a.begin(),a.end());
     for(int h:{2,4,8,16,32,64}){
        int c=0,u=0,g=0,L=0,nc=0,wri=0;
        for(int i=0,j;i<(int)a.size();i=j){
          j=i+1;auto&r=rows[a[i].second];
          int gg=1,ll=1,k=!r.p;int aa=r.p?-1:i,bb=-1;
          for(;j<(int)a.size()&&!a[i].first.compare(0,h*(1+(s==0)),a[j].first,0,h*(1+(s==0)));j++){
            auto&z=rows[a[j].second];
            gg&=z.n==r.n&&z.ga==r.ga&&z.gb==r.gb;ll&=z.n==r.n;
            if(!z.p){
              k++;
              if(aa<0)aa=j;
              else{
                auto&y=rows[a[aa].second];
                if(y.ga!=z.ga||y.gb!=z.gb||y.n!=z.n)bb=j;
              }
            }
          }
          c++;u+=j-i==1;g+=gg*(j-i);L+=ll*(j-i);nc+=(j>i+1)*k;
          if(h==64&&s==0&&aa>=0&&bb>=0&&wri<500){
             wri++;wit<<q<<","<<rows[a[aa].second].word<<","<<rows[a[bb].second].word<<","<<k<<","<<j-i<<"\n";
          }
        }
        obs<<q<<","<<s<<","<<h<<","<<a.size()<<","<<c<<","<<u<<","<<g<<","<<L<<","<<nc<<"\n";obs.flush();wit.flush();
     }
   }
 }
}
