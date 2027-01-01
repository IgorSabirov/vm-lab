// After M=0. Sparse integer coordinate replay, one actual tick at a time.
// Passive tags are assigned afresh at the checkpoint. We use no return
// formula for propagation. Keep even collisions at a boundary.
#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <cassert>
#include <algorithm>
#include <cstdint>
using namespace std;
struct Tag{int p,id,turn;};
struct Rec{int hits=0,first=-1,second=-1,third=-1,last=-1,gap=-1,turn=-1;};
int main(int argc,char**argv){
 assert(argc==2);string dir=string(argv[1])+"/long/";
 ifstream in(dir+"seeds.txt");assert(in);
 string id,law,initial,s;int start;
 ofstream o(dir+"results.csv");o<<"id,ray,n0,start,na,nb,P,stop,nend,first_repeat,first_third,all_third,meetings,triples,bad_delta,bad_w,overlap_frames,peak_gap\n";
 while(in>>id>>law>>initial>>start>>s){
    vector<Tag>x,y;
    int n=s.size();
    for(int i=0;i<n;i++){
       if((s[i]-'0')&1)x.push_back({i,(int)x.size(),0});
       if((s[i]-'0')&2)y.push_back({i,(int)y.size(),0});
       assert(s[i]!='1'||s[(i+1)%n]!='2');
    }
    const int a=x.size(),b=y.size(),P=a*b;assert(P>0);
    vector<Rec> rec(P);int remain=P,hits=0,triples=0,bad=0,badw=0,far=0,rep=-1,third=-1,done=-1;
    ifstream check(dir+id+".overlap"); int ct=-1,cl=0,cc=0,verified=0;uint64_t hash=0;
    auto read=[&](){if(!(check>>ct>>cl>>cc>>hash))ct=-1;};read();
    int t=start;
    for(;;t++){
      if(ct==t){
          assert(n==cl); vector<uint8_t> z(n);
          for(auto v:x)z[v.p]|=1;
          for(auto v:y)z[v.p]|=2;
          uint64_t h=0;for(auto u:z)h=h*65599ULL+u+1;
          assert(h==hash);verified++;
      }
      int i=0,j=0,shift=0;
      bool wrap=x[0].p==0;
      while(i<a&&j<b){
         Tag &u=x[i],&v=y[j];
         if(u.p<v.p){u.p+=shift-1;i++;}
         else if(u.p>v.p){v.p+=shift;j++;}
         else {
            Rec &r=rec[u.id*b+v.id];hits++;r.hits++;
            if(r.hits==1)r.first=t;
            if(r.hits==2){r.second=t;if(rep<0)rep=t;}
            if(r.hits==3){r.third=t;remain--;if(third<0)third=t;if(!remain)done=t;}
            if(r.hits>1){
               if(u.turn-r.turn!=1)badw++;
               if(r.hits>2){triples++;bad+=(t-r.last-r.gap!=P);}
               r.gap=t-r.last;far=max(far,r.gap);
            }
            r.last=t;r.turn=u.turn;
            u.p+=shift-1;shift++;v.p+=shift;i++;j++;
         }
      }
      for(;i<a;i++)x[i].p+=shift-1;
      for(;j<b;j++)y[j].p+=shift;
      if(ct==t){assert(cc==shift);read();}
      if((!remain&&ct<0)||t>=start+10*P+20*(int)initial.size())break;
      n+=shift;
      if(wrap){assert(x.front().p==-1);x.front().p=n-1;x.front().turn++;rotate(x.begin(),x.begin()+1,x.end());}
    }
    assert(ct<0&&remain==0);
    o<<id<<','<<(law=="A"?1:-1)<<','<<initial.size()<<','<<start<<','<<a<<','<<b<<','<<P<<','<<t<<','<<n<<','<<rep<<','<<third<<','<<done<<','<<hits<<','<<triples<<','<<bad<<','<<badw<<','<<verified<<','<<far<<'\n';o.flush();
    ofstream f(dir+id+".csv");f<<"a,b,meetings,t0,t1,t2,last,second_difference\n";
    for(int i=0;i<a;i++)for(int j=0;j<b;j++){
       auto r=rec[i*b+j]; f<<i<<','<<j<<','<<r.hits<<','<<r.first<<','<<r.second<<','<<r.third<<','<<r.last<<','<<r.third-2*r.second+r.first<<'\n';
    }
    assert(f&&bad==0&&badw==0);
 }
}
