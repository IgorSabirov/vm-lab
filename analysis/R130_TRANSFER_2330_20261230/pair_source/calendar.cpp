#define NO_MAIN
#include "census.cpp"
struct Node{int t,h,o,nextA=-1,nextB=-1;};
int mod(int x,int n){return (x%n+n)%n;}
ofstream calc,walk,events,progress;
string hx(const Ring&x){string z;for(auto u:x)z+=hexit[u.m];return z;}
int rotmatch(const Ring& x,const Ring& y){
 if(x.size()!=y.size())return 0;
 int v=0;for(int i=0;i<(int)x.size();i++){
  bool same=true,tags=true;
  for(int j=0;j<(int)x.size();j++){
    auto a=x[(i+j)%x.size()],b=y[j];if(a.m!=b.m){same=false;break;}tags&=a.a==b.a&&a.b==b.b;
  }
  if(same)v=max(v,1+int(tags));
 }
 return v;
}
void drive(string z,char law,int sign,int T,bool explore){
 int p,q;Ring x=init(z,p,q),tmp,original=x;setlaw(law,sign);
 string id=z+","+lawname(law,"base")+","+to_string(sign)+",";
 int P=p*q;
 vector<Node> v;vector<vector<int>>byPair(P);
 vector<int>aa(p,-1),bb(q,-1),held(P,-2);
 vector<Clock>rawclock(P),passclock(P);
 int length=x.size(),ns=0,nm=0,npos=0,nneg=0,nflat=0,visible=0,inward=0,outward=0,linger=0,m0=0,per=0,tagper=0;
 int focusA=0,focusB=(z.rfind("23",0)==0&&q>=2)?1:0,focus=focusA*q+focusB;
 int next=0;
 for(int t=0;t<=T;){
   int n=x.size();
   if(explore){
    if(!tagper&&t){int status=rotmatch(x,original);if(status&&!per)per=t;if(status==2)tagper=t;}
    if(t==next){
      auto& pc=passclock[focus];auto& rc=rawclock[focus];
      progress<<id<<t<<','<<p<<','<<q<<','<<n<<','<<ns<<','<<nm<<','<<npos<<','<<nneg<<','<<nflat<<','<<per<<','<<tagper<<','<<rc.n<<','<<rc.eq<<','<<rc.neg<<','<<pc.n<<','<<pc.eq<<','<<pc.neg<<','<<pc.last<<','<<pc.prev<<'\n';
      next=t?2*t:1;
    }
   }
   if(t==T)break;
   if(explore&&t>=256&&law=='G'&&n>10){
     // Fast free flight. No adjacency, on-site contact, split or merger in skipped steps.
     int skip=next-t;
     int ap[48],bp[48];for(int k=0;k<n;k++){if(x[k].a>=0)ap[x[k].a]=k;if(x[k].b>=0)bp[x[k].b]=k;}
     for(int a=0;a<p;a++)for(int b=0;b<q;b++){int d=mod(sign*(ap[a]-bp[b]),n);skip=min(skip,d==n-1?0:d-2);}
     if(skip>1){
       tmp.assign(n,Cell{});
       for(int a=0;a<p;a++){int i=ap[a];int j=mod(i-sign*skip,n);tmp[j].m|=x[i].m&5;tmp[j].a=a;}
       for(int b=0;b<q;b++){int i=bp[b];tmp[i].m|=x[i].m&10;tmp[i].b=b;}
       if(skip%2)for(auto&u:tmp)u.m=trans[u.m];
       nflat+=skip;t+=skip;x.swap(tmp);continue;
     }
   }
   string before;if(explore&&t<128)before=hx(x);
   if(sign<0)stream(x,-1);
   string yi;if(explore&&t<128)yi=hx(x);
   int rawM=-1,passM=-1;
   for(int k=0;k<n;k++){
     Cell c=x[k],r=x[(k+1)%n];int a=c.a,b=c.b,hold=0,exit=0;string kind;
     if(a>=0&&b>=0){
       int i=a*q+b;visible++;rawclock[i].hit(t,P);if(i==focus)rawM=c.m;
       if(law=='G'&&c.m==(sign==1?12:3)){
         held[i]=t;linger++;kind="hold";
       }else{
         hold=held[i]==t-1;
         exit=c.m==(sign==1?3:12);kind=exit?"out_split":"plain";
       }
     }else if(joins(c.m,r.m)){
       a=max(a,r.a);b=max(b,r.b);
       if((c.m==1)==(sign==1)){
         kind="out_merge";outward++;
         if(!explore){
           if(aa[a]>=0||bb[b]>=0){
             assert(aa[a]==bb[b]&&aa[a]>=0);
             auto& prev=v[aa[a]];assert(prev.t+1==t&&prev.o==0);prev.o=-1;
           }else {assert(!t);m0++;}
         }
       }else {hold=-1;kind="in_merge";inward++;}
     }else continue;
     int i=a*q+b;
     bool pass=kind!="hold"&&kind!="out_merge";
     if(pass){
       passclock[i].hit(t,P);if(i==focus)passM=c.m;
       if(!explore){
         int j=v.size();v.push_back({t,hold,exit});byPair[i].push_back(j);
         if(aa[a]>=0)v[aa[a]].nextA=j;
         if(bb[b]>=0)v[bb[b]].nextB=j;
         aa[a]=bb[b]=j;
       }
     }
     if(explore&&(t<128||(i==focus&&t<4096))){
       events<<id<<t<<','<<n<<','<<a<<','<<b<<','<<(i==focus)<<','<<hexit[c.m];
       if(kind=="in_merge"||kind=="out_merge")events<<hexit[r.m];
       events<<','<<kind<<','<<(c.a>=0&&c.b>=0)<<','<<pass<<'\n';
     }
   }
   int a,b;geom(x,tmp,a,b);if(sign>0)stream(x,1);
   ns+=a;nm+=b;assert(int(x.size())==length+ns-nm);npos+=a>b;nneg+=a<b;nflat+=a==b;
   if(explore&&t<128){
    walk<<id<<t<<','<<before<<','<<yi<<','<<hx(x)<<','<<a<<','<<b<<','<<(rawM>=0)<<','<<(passM>=0)<<'\n';
   }
   t++;
 }
 assert(npos+nneg+nflat==T);if(explore)return;
 ll tiles=0,trips=0,plus=0,eq=0,zero=0,minus=0,vo=0,vh=0,all=0,rawTrips=0,rawEq=0;
 int minD=999,maxD=-999,valid=0;
 for(auto& f:v){
   if(f.nextA<0||f.nextB<0)continue;
   auto& l=v[f.nextA];auto& r=v[f.nextB];
   assert(l.nextB==r.nextA);if(l.nextB<0)continue;
   auto& g=v[l.nextB];assert(g.t-l.t-r.t+f.t==f.o+g.h);tiles++;
 }
 for(int idx=0;idx<P;idx++){
   auto& c=byPair[idx];auto& clock=rawclock[idx];rawTrips+=clock.bad+clock.eq;rawEq+=clock.eq;
   bool good=true;
   for(int k=2;k<(int)c.size();k++){
     int root=c[k-2],mid=c[k-1],end=c[k];
     int d=v[end].t-2*v[mid].t+v[root].t;
     int x0=root,so=0,sh=0;
     for(int row=0;row<p;row++){
       int y=x0;
       for(int col=0;col<q;col++){
         assert(y>=0);
         so+=v[y].o;
         y=v[y].nextA;
         assert(y>=0&&v[y].nextB>=0);
         sh+=v[v[y].nextB].h;
       }
       if(!row)assert(y==mid);
       if(row==p-1)assert(v[y].nextB==end);
       x0=v[x0].nextB;
     }
     assert(x0==mid);assert(d==so+sh);
     trips++;eq+=d==P;good&=d==P;plus+=d>0;zero+=d==0;minus+=d<0;vo+=so;vh+=sh;minD=min(d,minD);maxD=max(d,maxD);
   }
   if(c.size()>=3){valid++;all+=good;}
 }
 calc<<id<<P<<','<<ns<<','<<nm<<','<<visible<<','<<linger<<','<<inward<<','<<outward<<','<<m0<<','<<v.size()<<','<<tiles<<','<<trips<<','<<eq<<','<<minus<<','<<zero<<','<<plus<<','<<vo<<','<<vh<<','<<valid<<','<<all<<','<<rawTrips<<','<<rawEq<<','<<(trips?to_string(minD):"")<<','<<(trips?to_string(maxD):"")<<'\n';
}
int main(int argc,char**argv){
 string dir=argv[1];calc.open(dir+"/signed.csv");walk.open(dir+"/trace.csv");events.open(dir+"/events.csv");progress.open(dir+"/long.csv");
 calc<<"word,law,sign,P,splits,merges,raw,hold,in_merge,out_merge,initial_out,exits,cells,triples,eqP,neg,zero,pos,sumO,sumH,pairs3,all_eqP,raw_triples,raw_eqP,minD,maxD\n";
 walk<<"word,law,sign,t,X,Y,next,splits,merges,focus_met,focus_pass\n";
 events<<"word,law,sign,t,L,A,B,focus,block,kind,met,pass\n";
 progress<<"word,law,sign,t,p,q,L,splits,merges,gains,losses,flat,mask_period,tag_period,raw_count,raw_eqP,raw_neg,pass_count,pass_eqP,pass_neg,last_pass,previous_pass\n";
 ifstream inp(dir+"/runs.csv");string line;getline(inp,line);
 while(getline(inp,line)){int i=line.find(',');if(line[i+1]=='G')drive(line.substr(0,i),'G',line[i+3]=='1'?1:-1,256,false);}
 calc.close();
 for(string z:{"2330","2303","23302330","906","33","30","300","3","303","906834","F0","F0000","480000480000","484848","C0C0C0C0C0C0C0","C00000000000C00000000000C00000000000"})
   for(int s:{1,-1}){
    if(z=="2330"||z=="2303"||z=="23302330"||z=="303"||z=="3")drive(z,'C',s,1024,true);
    int T=(z=="2330"||z=="2303"||z=="23302330"||z=="906"||z=="33"||z=="3"||z=="906834")?1048576:4096;
    drive(z,'G',s,T,true);
   }
}
