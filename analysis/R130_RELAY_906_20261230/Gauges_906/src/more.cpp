#include "model.h"
// Shifts in 3 positions are just bit-field packing, no hashing.
const int H=24;
struct Record {string w; int p=0; string a[2][8];};
int main(){
 ofstream out("out/more.csv"),witness("out/extra.csv");
 out<<"N,known_positions,mode,starts,classes,singletons,ambiguous,periodic_proved,largest,last_change_within_H\n";
 witness<<"N,known_positions,mode,size,w1,p1,w2,p2\n";
 for(int n=3;n<=6;n++){
   vector<Record> rows;
   for(int i=1;i<n;i++)for(int j=i+1;j<n;j++)for(int k=0;k<n;k++)for(int l=k+1;l<n;l++)for(int m=l+1;m<n;m++){
     for(int t=0;t<729;t++){
       State z;z.n=n;fill(z.x,z.x+n,State::V{0,0});int v=t;
       auto c=[&](){int r=v%3;v/=3;return r+1;};
       z.x[0].a=c();z.x[i].a=4+c();z.x[j].a=8+c();z.x[k].b=c();z.x[l].b=4+c();z.x[m].b=8+c();
       Record r;r.w=z.word();int h=0;
       for(int s:{1,-1}){
         State x;x.n=n;copy(z.x,z.x+n,x.x);
         for(int u=0;u<H;u++){
           State old;old.n=x.n;copy(x.x,x.x+x.n,old.x);auto a=x.step(s);
           for(int l=0;l<5;l++)r.a[h][l].push_back(a.coded[l]);
           int b[3]={};
           auto&state=s>0?old:x;
           for(int e=0;e<state.n;e++)if(state.x[e].a){
              auto d=state.x[e];int hi=State::c(d.a)/2,hb=State::c(d.b)/2,shift=2*(d.a>>2);
              b[0]|=(1+hi-hb)<<shift;
              b[1]|=(hi+hb)<<shift;
              b[2]|=(hi+2*hb)<<shift;
           }
           for(int l=0;l<3;l++)r.a[h][5+l].push_back(b[l]);
           if(s>0&&!r.p&&x.same(z))r.p=u+1;
           if(s<0&&r.p&&u+1==r.p)assert(x.same(z));
         }h++;
       }
       rows.push_back(move(r));
     }
   }
   for(int known:{1,0})for(int mode=0;mode<8;mode++){
     vector<pair<string,int>> v;
     
     for(int j=0;j<(int)rows.size();++j){
       auto&r=rows[j];string key;
       for(int k=0;k<H;k++){
          int a=r.a[0][mode][k],b=r.a[1][mode][k];
          key+=char(a);key+=char(b);
       }v.emplace_back(move(key),j);
     }
     if(known)for(auto it=v.begin();it!=v.end();it+=729)sort(it,it+729);
     else sort(v.begin(),v.end());
     int cl=0,un=0,pp=0,ma=0,last=0,ex=0;
     for(int i=0,j;i<(int)v.size();i=j){
       int end=known?((i/729+1)*729):int(v.size());cl++;
       for(j=i+1;j<end&&v[j].first==v[i].first;j++);
       if(j<end){
         int d=0;while(v[i].first[d]==v[j].first[d])d++;
         last=max(last,d/2+1);
       }
       int g=j-i;ma=max(ma,g);
       if(g==1){un++;continue;}
       bool ok=true;int p=0;
       for(int k=i;k<j;k++){
         int q=rows[v[k].second].p;
         if(!q||(p&&p+q-gcd(p,q)>H))ok=false;
         if(!p)p=q;
       }
       if(ok)pp+=g;
       if(ex++<3||g>=12){
         witness<<n<<","<<known<<","<<mode<<","<<g;
         for(int k=i;k<i+2;k++){auto&r=rows[v[k].second];witness<<","<<r.w<<","<<r.p;}
         witness<<"\n";
       }
     }
     out<<n<<","<<known<<","<<mode<<","<<v.size()<<","<<cl<<","<<un<<","<<v.size()-un<<","<<pp<<","<<ma<<","<<last<<"\n";
     out.flush();
   }
 }
}
