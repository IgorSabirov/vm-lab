#include "../extension/model.h"
struct Code {unsigned char data[76];int idx;};
struct Periodic {string word;int p,b;unsigned short start;string cy[4];};
string op[]={"E","XOR","OR","31"};
string root(string s){
 for(int k=1;k<=(int)s.size();k++)if(!(s.size()%k)&&s.compare(k,string::npos,s,0,s.size()-k)==0)return s.substr(0,k);
 abort();
}
int main(){
 vector<Periodic> list;
 vector<State> supports;
 for(int n=3;n<=9;n++)
   for(int i=1;i<n;i++)for(int j=i+1;j<n;j++)for(int k=0;k<n;k++)for(int l=k+1;l<n;l++)for(int m=l+1;m<n;m++){
    State x{};x.n=n;x.x[0].a=1;x.x[i].a=5;x.x[j].a=9;x.x[k].b=1;x.x[l].b=5;x.x[m].b=9;
    supports.push_back(x);
   }
 #pragma omp parallel for schedule(dynamic,16)
 for(int t=0;t<(int)supports.size();t++)for(int f=0;f<729;f++){
    State x=supports[t];int c=f;
    for(int j=0;j<x.n;j++)for(auto u:{&x.x[j].a,&x.x[j].b})if(*u){*u+=c%3;c/=3;}
    int dy[160],e[160],q[160];State z=x;
    for(int h=0;h<160;h++){
       int n=z.n;auto a=z.step(1);
       dy[h]=4*(3+z.n-n)+2*((a.y>>2)&1);
       e[h]=a.e&7;q[h]=(a.relay>>1)&1;
       if(z.same(x)){
          for(int b=0;b<3;b++){
             Periodic p;p.word=x.word();p.p=h+1;p.b=b;
             for(int j=0;j<=h;j++){
                int bit=(e[j]>>(2-b))&1;
                p.cy[0]+=char(dy[j]+bit);p.cy[1]+=char(dy[j]+(bit^q[j]));
                p.cy[2]+=char(dy[j]+(bit|q[j]));p.cy[3]+=char(dy[j]+q[j]);
             }
             for(auto &u:p.cy)u=root(u);
             #pragma omp critical
             list.push_back(p);
          }
          break;
       }
    }
 }
 assert(list.size()==9460962-9243450);
 sort(list.begin(),list.end(),[](auto&a,auto&b){return tie(a.word,a.b)<tie(b.word,b.b);});
 ofstream o("cycles.csv"),w("periodic_examples.csv");
 o<<"third,states,classes,unique,nonunique,nonunique_position\n";
 w<<"third,w1,b1,p1,w2,b2,p2,record_period\n";
 for(int j=0;j<4;j++){
    map<string,vector<int>>g;int total=0,singles=0,diff=0,n=0;
    for(int i=0;i<(int)list.size();i++)if(j!=3||!list[i].b){g[list[i].cy[j]].push_back(i);total++;}
    auto pos=[](string s){for(auto &c:s){int v=isdigit(c)?c-'0':c-'A'+10;c=char(bool(v&5)+2*bool(v&10));}return s;};
    for(auto &[seq,idx]:g){
      if(idx.size()==1){singles++;continue;}
      auto &a=list[idx[0]];
      for(auto id:idx){
        auto &b=list[id];
        if(pos(a.word)!=pos(b.word)){
           diff+=idx.size();
           if(n++<20)w<<op[j]<<','<<a.word<<','<<a.b<<','<<a.p<<','<<b.word<<','<<b.b<<','<<b.p<<','<<seq.size()<<'\n';
           break;
        }
      }
    }
    o<<op[j]<<','<<total<<','<<g.size()<<','<<singles<<','<<total-singles<<','<<diff<<endl;
 }
}
