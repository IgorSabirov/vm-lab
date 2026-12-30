// All nonempty two-track rings with individually stationary bit counts.
// Statistics use labelled multiplicities; return to a rotation proves stationarity for every integer time.
#define AUDIT 
#include "count.cpp"
struct Track{ W raw;int ones;vector<int> fix;bool minimal;
 Track(W a,int k):raw(a),ones(k),minimal(true){
   for(int i=0;i<(int)a.size();i++){W b=a.substr(i)+a.substr(0,i);if(b<a)minimal=false;if(b==a)fix.push_back(i);}
 }
};
struct Hist{
 I64 n=0,neutral=0,stays=0,moving=0,open=0;int max_exit=0;
};
bool rotmatch(const W&w,const W&z){return w.size()==z.size()&&(w+w).find(z)<w.size();}
int main(int argc,char**argv){
 assert(argc==2);string root=string(argv[1])+"/";
 ofstream bulk(root+"steady.csv"),proof(root+"cycles.csv");
 bulk<<"N,kA,kB,words,neutral,cycles,changing,open,max_exit_forward\n";
 proof<<"N,kA,kB,state,multiplicity,period,changes,max_length\n";
 for(int n=1;n<=9;n++){
    vector<Track> lst;W u(n,0);
    for(int i=1;i<(1<<(2*n));i++){
       int p=0,x=0;
       for(int j=0;j<n;j++){int c=(i>>(2*j))&3;u[j]=char(c);p+=c%2;x+=c/2;}
       if(p==x)lst.emplace_back(u,p);
    }
    assert(lst.size()==C(2*n,n)-1);
    map<pair<int,int>,Hist> res;I64 total=0,cyc=0,open=0;
    for(auto &a:lst)if(a.minimal)for(auto&b:lst){
       bool take=true;int m=0;
       for(int r:a.fix){
          if(!r){m++;continue;}
          auto z=b.raw.substr(r)+b.raw.substr(0,r);
          if(z<b.raw){take=false;break;}
          m+=z==b.raw;
       }
       if(!take)continue;
       m=n/m;
       int ra=0,rb=0;
       for(int i=0;i<n;i++){
          int x=a.raw[i],y=b.raw[i];u[i]=v(x,y);
          if(x&&y){ra+=(x==3)-(x==1);rb+=(y==3)-(y==1);}
       }
       auto&h=res[{a.ones,b.ones}];h.n+=m;total+=m;
       if(ra||rb)continue;
       h.neutral+=m;
       W y=u;int t,changes=0,maxl=n;
       for(t=1;t<=8192;t++){
           W z=step(y,G,1);Counts c(z);check(Counts(y),c);
           if(c.x[0]!=a.ones||c.x[1]!=b.ones){h.max_exit=max(h.max_exit,t);break;}
           changes+=z.size()!=y.size();maxl=max(maxl,(int)z.size());
           if(rotmatch(z,u)){
              h.stays+=m;cyc+=m;if(changes)h.moving+=m;
              assert(a.ones>=2&&b.ones>=2);
              proof<<n<<","<<a.ones<<","<<b.ones<<","<<hx(rotmin(u))<<","<<m<<","<<t<<","<<changes<<","<<maxl<<"\n";
              break;
           }
           y.swap(z);
       }
       if(t>8192){open+=m;h.open+=m;}
    }
    for(auto&[k,h]:res){
        I64 l=C(n,k.first),r=C(n,k.second);assert(h.n==l*l*r*r);
        bulk<<n<<","<<k.first<<","<<k.second<<","<<h.n<<","<<h.neutral<<","<<h.stays<<","<<h.moving<<","<<h.open<<","<<h.max_exit<<"\n";
    }
    assert(total==I64(lst.size())*lst.size());
    cout<<n<<" candidates "<<total<<" stationary "<<cyc<<" open "<<open<<endl;
 }
}
