#include "model.h"
const int H=20;
int sample_slice(const State& x){
    int u=0;
    for(int j=0;j<x.n;++j){
        auto w=x.x[j];
        if(w.a)u|=(1+State::c(w.a)/2-State::c(w.b)/2)<<(2*(w.a>>2));
    }return u;
}
int main(){
 ofstream out("out/extend.csv"),wit("out/pairs.csv");
 out<<"N,mode,starts,classes,unique,last_change,limiting_left,limiting_right\n";
 wit<<"N,mode,word1,word2\n";
 for(int n=3;n<=9;n++){
   int cl[3]={},un[3]={},sz=0,top[3]={},amb[3]={};
   pair<string,string> worst[3];
   for(int i=1;i<n;i++)for(int j=i+1;j<n;j++)for(int k=0;k<n;k++)for(int l=k+1;l<n;l++)for(int m=l+1;m<n;m++){
     array<pair<array<unsigned short,H>,int>,729> sig[3];
     string name[729];
     for(int t=0;t<729;t++){
       State z;z.n=n;fill(z.x,z.x+n,State::V{0,0});int v=t;
       auto c=[&](){int r=v%3;v/=3;return r+1;};
       z.x[0].a=c();z.x[i].a=4+c();z.x[j].a=8+c();z.x[k].b=c();z.x[l].b=4+c();z.x[m].b=8+c();
       name[t]=z.word();
       State p,q;for(auto u:{&p,&q}){u->n=n;copy(z.x,z.x+n,u->x);}
       for(auto& mode:sig)mode[t].second=t;
       for(int a=0;a<H;a++){
           int s=sample_slice(p);
           auto r=p.step(1),b=q.step(-1);
           sig[0][t].first[a]=r.coded[0]*64+b.coded[0];
           sig[1][t].first[a]=r.coded[1]*64+b.coded[1];
           sig[2][t].first[a]=s*64+sample_slice(q);
       }
       ++sz;
     }
     for(int mode=0;mode<3;mode++){
       auto &list=sig[mode];sort(list.begin(),list.end());
       for(int a=0,b;a<729;a=b){
         for(b=a+1;b<729&&list[b].first==list[a].first;b++);
         ++cl[mode];
         if(b==a+1)++un[mode];
         else if(amb[mode]++<10)wit<<n<<","<<mode<<","<<name[list[a].second]<<","<<name[list[a+1].second]<<"\n";
         if(b<729){
           int d=0;while(list[a].first[d]==list[b].first[d])++d;
           if(d+1>top[mode]){top[mode]=d+1;worst[mode]={name[list[a].second],name[list[b].second]};}
         }
       }
     }
   }
   for(int a=0;a<3;a++)out<<n<<","<<a<<","<<sz<<","<<cl[a]<<","<<un[a]<<","<<top[a]<<","<<worst[a].first<<","<<worst[a].second<<"\n";
   out.flush();wit.flush();
 }
}
