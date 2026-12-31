#define main original_main
#include "full.cpp"
#undef main
struct H{size_t operator()(const R&v) const noexcept{return ((v.a*8191+v.b)*524287+v.c)*65537+v.d+v.n;}};
bool operator==(const R&v,const R&w){return v.a==w.a&&v.b==w.b&&v.c==w.c&&v.d==w.d&&v.n==w.n;}
int main(int argc,char **argv){
 ifstream in(argv[1]);string l;getline(in,l);int i=0;
 set<int>sel;int j;while(cin>>j)sel.insert(j);
 cout<<"row,hit,high,stable,cost,plan"<<endl;
 while(getline(in,l)){
   if(!sel.count(++i))continue;
   istringstream f(l);string a[6];for(auto&q:a)getline(f,q,',');
   R x=R::parse(a[3]),y=R::parse(a[4]);
   struct Plan{int cost;string acts;};using M=unordered_map<R,Plan,H>;
   M prev,tmp;prev.emplace(y,Plan{0,""});set<string>old;int peak=0,hit=0,stable=-1;Plan match{-1,""};
   for(int t=0;t<144;t++){
     tmp.clear();auto C=y.cmd(-1);y.step(C,-1);
     for(const auto &[z,path]:prev){
       auto u=z.cmd(-1);if(u.countE!=C.countE)continue;
       R w=z;w.I(u);if(w.n!=y.n)continue;
       w.L(-1);U pos=w.A()&w.B(),m=t?((pos&w.b)|((pos&w.d)<<32)):0;
       for(U sub=m;;sub=(sub-1)&m){
         R v=w;v.a^=uint32_t(sub);v.c^=sub>>32;v.Q(-1);
         int k=path.cost+pc(sub);auto it=tmp.find(v);
         if(it==tmp.end()||it->second.cost>k){
          string record=path.acts;
          if(sub){record+=to_string(t)+"@";
           for(U p=sub;p;p&=p-1){int h=__builtin_ctzll(p);record+=to_string(h%32)+(h<32?"A":"B");}
           record+="/";
          }
          tmp[v]={k,record};
         }
         if(!sub)break;
       }
     }
     peak=max(peak,int(tmp.size()));
     if(peak>200000){hit=-1;break;}
     prev.swap(tmp);
     x.step(x.cmd(-1),-1);
     if(!hit && x.n==y.n){
       R a=x;
       for(int shift=0;shift<x.n;++shift){
         auto it=prev.find(a);
         if(it!=prev.end() && (!hit||it->second.cost<match.cost)){hit=t+1; match=it->second;}
         a.Q(1);a.c=right1(a.c,a.n);a.d=right1(a.d,a.n);
       }
     }
     if((t+1)%72==0){
       set<string>now;
       for(auto&[z,p]:prev){
         
         string h=z.str(),a=h;h+=h;
         for(int k=1;k<z.n;k++)if(h.compare(k,z.n,a)<0)a=h.substr(k,z.n);
         now.insert(a);
       }
       
       if(t==143)stable=now==old;
       old.swap(now);
     }
   }
   cout<<i<<","<<hit<<","<<peak<<","<<stable<<","<<match.cost<<","<<match.acts<<endl;
 }
}
