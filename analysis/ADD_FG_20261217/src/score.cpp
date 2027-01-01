#include <bits/stdc++.h>
using namespace std;
using LL=long long;
struct Event{int kind,pos;};
struct Frame{int n=0;vector<Event> events;};
struct Line{
 string key,txt;
 ifstream in;
 Line(const string& f):in(f){assert(in);getline(in,txt);advance();}
 void advance(){
  if(!getline(in,txt)){key="";return;}
  key=txt.substr(0,txt.find(',',txt.find(',')+1));
 }
};
vector<int> nums(string_view s){
 vector<int> v;const char* p=s.data();const char* end=p+s.size();
 while(p<end){
  if(*p==' '||*p==','){p++;continue;}
  int x;auto w=from_chars(p,end,x);assert(w.ec==errc());v.push_back(x);p=w.ptr;
 }
 return v;
}
struct Hit{int t,i,u,v;};
int uid(int u,int v){return min(u,v)*32768+max(u,v);}
struct Token{
 int t,n,lane;vector<int> marks,ord,loc;
 Token(const string &s,size_t p){
    size_t q=p;vector<vector<int>> v;
    for(int i=0;i<6;i++){
        q=s.find(',',p);v.push_back(nums(string_view(s).substr(p,q-p)));p=q+1;
    }
    t=v[0][0];n=v[1][0];lane=v[2][0];marks=move(v[3]);ord=move(v[4]);loc=move(v[5]);
    assert(ord.size()==loc.size());
 }
};
struct Arc{int own=0,foreign=0,merge=0;};
Arc trace(const vector<Frame>& w,int t,int stop,int s,int d,int own){
 Arc ans;
 for(int k=t;k<stop;k++){
    const Frame& a=w[k];int n=a.n;
    assert(d>0 && d<=n);
    int cut=!a.events.empty()&&a.events.back().pos==n-1&&a.events.back().kind<0; // may also be a split at n when seam wraps
    if(!a.events.empty()&&a.events.back().pos>=n)cut=1;
    int j=s<cut?s+n:s;
    int f=j-cut, change=0;
    for(auto e:a.events){
       int dist=(s-e.pos+2*n)%n;
       if(e.pos<j)f+=(e.kind>0?1:-1);
       if(dist>0&&dist<d){
           change+=(e.kind>0?1:-1);
           if(e.kind<0)ans.merge++;
           else if(e.kind==own)ans.own++;
           else ans.foreign++;
       }
    }
    d+=change-1;
    int nn=w[k+1].n;
    s=(f+nn-1)%nn;
 }
 assert(d==0);
 return ans;
}
int barrier(const vector<Frame>& w,int t,int s,int d,int own){
 // -1 unknown at horizon; a nonnegative value is a permanent obstacle,
 // -2 is reserved in the csv for complete / inapplicable.
 for(int k=t;k<int(w.size());k++){
    const Frame& a=w[k];int n=a.n;assert(d>0&&d<=n);
    int cut=!a.events.empty()&&a.events.back().pos==n-1&&a.events.back().kind<0;
    int j=s<cut?s+n:s, f=j-cut, change=0;
    for(auto e:a.events){
       int dist=(s-e.pos+2*n)%n;
       if(e.pos<j)f+=(e.kind>0?1:-1);
       if(dist>0&&dist<d){
           if(e.kind>0&&e.kind!=own)return k;
           change+=(e.kind>0?1:-1);
       }
    }
    if(k+1==int(w.size()))break;
    d+=change-1;
    int nn=w[k+1].n;
    s=(f+nn-1)%nn;
 }
 return -1;
}
int main(int argc,char**argv){
 assert(argc==3); string root=argv[1];ios::sync_with_stdio(false);
 ifstream seeds(root+"/seeds");
 Line h(root+"/heights.csv"), ev(root+"/events.csv"), tok(root+"/tokens.csv");
 ofstream o(argv[2]);assert(o);
 o<<"id,ray,t,u,v,n,p,q,K,M,T,R,U,finished,seenK,seenM,complete_v,wait,signed_drift,other_T,merges_T,other_W,merges_W,over,bad,valid,clean,barrier_T,barrier_W\n";
 string id,w;char law;int horizon,flag;
 while(seeds>>id>>law>>w>>horizon>>flag)for(int ray:{1,-1}){
   string key=id+","+to_string(ray);
   vector<Frame> frames(horizon+1);int maxtag=0;
   vector<Token> lines;
   int lastMerge=-1;
   int bmask=0;for(char c:w)bmask|=(1<<stoi(string(1,c),nullptr,16));
   int A[2]={},B[2]={};
   for(char c:w){int z=stoi(string(1,c),nullptr,16);A[0]+=(z&5)==1;A[1]+=(z&5)==4;B[0]+=(z&10)==2;B[1]+=(z&10)==8;}
   bool single=(!A[0]||!B[0]||!A[1]||!B[1]);
   while(h.key==key){
      auto v=nums(string_view(h.txt).substr(key.size()+1));frames[v[0]].n=v[1];
      if(v[8]||v[10])lastMerge=v[0];
      h.advance();
   }
   assert(frames.back().n>0);
   while(ev.key==key){
      auto v=nums(string_view(ev.txt).substr(key.size()+1));
      frames[v[0]].events.push_back({v[4],v[5]});maxtag=max(maxtag,v[2]);ev.advance();
   }
   bool valid=law!='B'&&law!='C';
   while(tok.key==key){
      if(valid||w.size()<128)lines.emplace_back(tok.txt,key.size()+1);
      tok.advance();
   }
   if(lines.empty())continue;
   vector<int> counts(maxtag+1+4*w.size());
   unordered_map<int,Hit> next;
   for(auto it=lines.rbegin();it!=lines.rend();++it){
      Token &x=*it;int t=x.t,n=x.n,m=x.ord.size();assert(n==frames[t].n);
      vector<int> roots;
      for(int i=0;i<m;i++)if(x.ord[i]>0&&find(x.marks.begin(),x.marks.end(),x.ord[i])!=x.marks.end()){
           assert(i>0&&x.ord[i-1]<0&&x.loc[i]==x.loc[i-1]);roots.push_back(i);
           counts[x.ord[i]]++;counts[-x.ord[i-1]]++;
      }
      assert(roots.size()==x.marks.size());
      for(int i:roots){
          int u=x.ord[i],v=-x.ord[i-1],s=x.loc[i],own=x.lane==1?3:12;
          auto ft=next.find(uid(u,v));int T=ft==next.end()?-1:ft->second.t-t;
          int p=0,q=0,finished=0,fv=0,over=0,bad=0;
          LL K=0,M=0,seenK=0,seenM=0,D=0,totW=0,wtOther=0,wtMerge=0;
          bool clean=single&&t>lastMerge;
          int ot=-1,mt=-1,firstD=0,barT=-2,barW=-2;
          vector<pair<int,int>> arcs; vector<int> col_height;
          for(int j=i+1;j<i+m-1;j++){
              int e=x.ord[j%m];int dist=(s-x.loc[j%m]+n)%n;assert(dist>0);
              if(e>0){
                 p++;K+=q;M+=LL(q)*q;col_height.push_back(q);
                 int seen=counts[e];auto hit=next.find(uid(e,v));
                 if(hit!=next.end()){
                    finished++;
                    seen-=hit->second.i==e?hit->second.u:hit->second.v;
                    bad+=(seen!=q);
                 }
                 over+=(seen>q);
                 seenK+=seen;seenM+=LL(seen)*seen;
              }else{
                 if(!q)firstD=dist;
                 q++;auto hit=next.find(uid(u,-e));
                 if(hit==next.end())continue;
                 fv++;D+=hit->second.t-t-dist;
                 if(valid)arcs.push_back({dist,hit->second.t});
              }
          }
          assert(M>=K && p*M>=K*K && (M-K)%2==0);
          LL W=(M-K)/2;
          if(valid&&T>=1){
             Arc z=trace(frames,t,t+T,s,n,own);
             assert(z.own==K && LL(n)+K+z.foreign-z.merge==T);
             ot=z.foreign;mt=z.merge;
          }
          if(valid&&q&&fv==q){
             // Each delay separately. Sorted heights allow a linear scan.
             int j=0,below=0;
             LL predicted=K;
             for(auto [dist,stop]:arcs){
                while(below<p && col_height[below]<=j)++below;
                predicted -= p-below;
                ++j;
                Arc z=trace(frames,t,stop,s,dist,own);
                assert(predicted==z.own && z.foreign==0 && stop-t-dist+z.merge==predicted);
                totW+=z.own;wtOther+=z.foreign;wtMerge+=z.merge;
             }
             assert(totW==W && D==W+wtOther-wtMerge);
          }
          if(valid){
             assert(ot<=0 && wtOther==0);
             if(T<0){
                barT=barrier(frames,t,s,n,own);
                assert(barT>=0||horizon-t<n+K);
             }
             if(fv<q){
                barW=barrier(frames,t,s,firstD,own);
                assert(barW>=0||horizon-t<firstD+K);
             }
             if(over||bad||(T>0&&(p!=finished||q!=fv))||(clean&&T>0&&T!=n+K)||(clean&&fv==q&&D!=W)){
               cerr<<key<<" t="<<t<<" over "<<over<<" bad "<<bad<<" T="<<T<<" p "<<p<<"/"<<finished<<" q "<<q<<"/"<<fv<<" clean "<<clean<<" W "<<W<<" D "<<D<<endl;abort();
             }
          }
          o<<key<<','<<t<<','<<u<<','<<v<<','<<n<<','<<p<<','<<q<<','<<K<<','<<M<<','<<T<<','<<(T>0?T-n-K:-9999999)<<','<<W<<','<<finished<<','<<seenK<<','<<seenM<<','<<fv<<','<<D<<','<<(fv==q?D-W:-9999999)<<','<<ot<<','<<mt<<','<<wtOther<<','<<wtMerge<<','<<over<<','<<bad<<','<<valid<<','<<clean<<','<<barT<<','<<barW<<'\n';
      }
      for(int i:roots){
         int u=x.ord[i],v=-x.ord[i-1];next[uid(u,v)]={t,u,counts[u],counts[v]};
      }
   }
 }
 assert(h.key.empty()&&ev.key.empty()&&tok.key.empty());
}
