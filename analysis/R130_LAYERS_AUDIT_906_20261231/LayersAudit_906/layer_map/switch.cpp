#include "state.hpp"
using States=unordered_set<R,H>;
bool generate(int s,int e,int n,const States& prev,States& next,int& peak){
 next.clear();next.reserve(prev.size());
 for(R a:prev){
   if(s==-1){auto c=a.cmd(-1);if(c.countE!=e)continue;a.I(c);if(a.n!=n)continue;}
   else a.Q(1);
   a.L(s);
   U pos=a.A()&a.B();
   U m=s==-1?((pos&a.b)|((pos&a.d)<<32)):((pos&a.a)|((pos&a.c)<<32));
   for(U sub=m;;sub=(sub-1)&m){
    R b=a;
    if(s==-1){b.a^=uint32_t(sub);b.c^=sub>>32;b.Q(-1);}
    else{b.b^=uint32_t(sub);b.d^=sub>>32;auto c=b.cmd(1);if(c.countE!=e){if(!sub)break;continue;}b.I(c);}
    if(b.n==n)next.emplace(b);
    if(!sub)break;
   }
 }
 peak=max(peak,int(next.size()));return next.size()<=150000;
}
States reduced(const States& p){
 States v; v.reserve(p.size());for(auto &u:p)v.insert(norm(u));return v;
}
int main(int argc,char **argv){
 ifstream in(argv[1]);string l;getline(in,l);int i=0;
 set<int>sel;int j;while(cin>>j)sel.insert(j);
 cout<<"row,left,right,stableY,stableX,phase,word"<<endl;
 vector<States> to(72);
 R prior={}; int rh=0; int rs=0;
 while(getline(in,l)){
   if(!sel.count(++i))continue;
   istringstream f(l);string a[6];for(auto&q:a)getline(f,q,',');
   R x=R::parse(a[3]),y=R::parse(a[4]);
   R X=x;int E[72],nx[72],ny[72];
   for(int t=0;t<72;t++){
    auto c=x.cmd(-1),d=y.cmd(-1);assert(c.countE==d.countE);
    nx[t]=x.n;ny[t]=y.n;E[t]=c.countE;x.step(c,-1);y.step(d,-1);
   }
   assert(X.rot(x));
   States p,q,first;
   if(!(norm(X)==prior)){
    prior=norm(X);rh=0;rs=-1;p={X};
    for(int t=143;t>=0;t--){
     int k=t%72;
     if(!generate(1,E[k],nx[k],p,q,rh))break;
     p.swap(q);
     if(t==72)first=reduced(p);
     if(t<72)to[k]=reduced(p);
     if(!t)rs=(first==to[0]);
    }
   }
   int lh=0,ls=-1;int sw=-1;string mid;
   if(rs==1){
    y=R::parse(a[4]);y.step(y.cmd(-1),-1);p={y};
    for(int t=1;t<=144;t++){
     int k=t%72;
     if(t>1){
      if(!generate(-1,E[(t-1)%72],ny[k],p,q,lh))break;
      p.swap(q);
     }
     if(sw<0&&nx[k]==ny[k]){
       for(auto&v:p)if(to[k].count(norm(v))){
          sw=t;mid=norm(v).str();break;
       }
     }
     if(t==72)first=reduced(p);
     if(t==144)ls=(first==reduced(p));
     if(sw>0)break;
    }
   }
   cout<<i<<","<<lh<<","<<rh<<","<<ls<<","<<rs<<","<<sw<<","<<mid<<endl;
 }
 return 0;
}
