#include "model.h"
const int H=160;
struct Input{
 string word;int n,p=0;int ga,gb;
 unsigned char d[2*H],y[2*H],e[2*H];
};
int main(){
 vector<Input> rows;rows.reserve(200000);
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
           int pos=2*u+(s<0);r.d[pos]=3+s*(x.n-N);r.y[pos]=(a.y>>2)&1;r.e[pos]=a.e&7;
        }
       }
       rows.push_back(move(r));
     }
   }
 }
 ofstream obs("out/shift.csv"),wit("out/ambig.csv"),per("out/return.csv");
 map<int,int> period;for(auto&r:rows)period[r.p]++;
 per<<"period_or_0,count_no_shift\n";for(auto&[p,x]:period)per<<p<<","<<x<<"\n";per.flush();
 obs<<"channels,h,starts,classes,full,positions_noBname,positions,length,not_returned_ambiguous,not_returned_position_ambiguous\n";
 wit<<"channels,word1,b1,p1,word2,b2,p2,size\n";
 for(int mode:{7,6,5,3}){
   string q=(mode&4?"D"s:"")+(mode&2?"Y"s:"")+(mode&1?"E"s:"");
   vector<pair<string,int>>a;a.reserve(600000);
   for(int i=0;i<(int)rows.size();i++){
       auto&r=rows[i];
       for(int b=0;b<3;b++){
         string key(2*H,0);
         for(int j=0;j<2*H;j++){
            key[j]=(mode&4?4*r.d[j]:0)+(mode&2?2*r.y[j]:0)+(mode&1?(r.e[j]>>(2-b))&1:0);
         }
         a.emplace_back(move(key),3*i+b);
       }
   }
   sort(a.begin(),a.end());
   for(int h:{2,4,8,16,32,64,77,96,128,160}){
    int c=0,u=0,g=0,L=0,nc=0,ng=0,f=0,wri=0;
    for(int i=0,j;i<(int)a.size();i=j){
      j=i+1;auto&r=rows[a[i].second/3];
      int gg=1,ll=1,bg=1,k=!r.p,aa=r.p?-1:i,bb=-1;
      for(;j<(int)a.size()&&!a[i].first.compare(0,2*h,a[j].first,0,2*h);j++){
         auto&z=rows[a[j].second/3];
         gg&=z.n==r.n&&z.ga==r.ga&&z.gb==r.gb;ll&=z.n==r.n;bg&=(a[i].second%3==a[j].second%3);
         if(!z.p){
           k++;
           if(aa<0)aa=j;
           else{
             auto&w=rows[a[aa].second/3];
             if(w.ga!=z.ga||w.gb!=z.gb||w.n!=z.n)bb=j;
           }
         }
      }
      c++;u+=j-i==1;g+=gg*(j-i);f+=gg*bg*(j-i);L+=ll*(j-i);nc+=(j>i+1)*k;ng+=(!gg)*k;
      if(h==H&&aa>=0&&j>i+1&&(mode==7||bb>=0)&&wri<2000){
        if(bb<0)bb=i==aa?i+1:i;
        wri++;
        auto &x=rows[a[aa].second/3],&y=rows[a[bb].second/3];
        wit<<q<<","<<x.word<<","<<a[aa].second%3<<","<<x.p<<","<<y.word<<","<<a[bb].second%3<<","<<y.p<<","<<j-i<<"\n";
      }
    }
    obs<<q<<","<<h<<","<<a.size()<<","<<c<<","<<u<<","<<g<<","<<f<<","<<L<<","<<nc<<","<<ng<<"\n";obs.flush();wit.flush();
   }
 }
}
