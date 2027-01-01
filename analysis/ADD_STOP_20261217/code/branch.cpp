#define main original_main
#include "check.cpp"
#undef main
W global(const W& x, int omit=-1){ // omit all splits, or just one on sorted tails
 W y;int n=x.size();
 for(int i=0;i<n;i++){
   int j=(i+1)%n;
   bool s=omit>=0&&x[i]==12&&i!=omit;
   bool t=omit>=0&&x[j]==12&&j!=omit;
   if(s)y.push_back(12);
   y.push_back((s?0:x[i]&10)+(t?0:x[j]&5));
 }
 return y;
}
Bits acts(const W& x){
 Bits e;
 for(int j=0,n=x.size();j<n;j++){
  B u=x[j],v=x[(j+1)%n];
  e.s+=u==3;e.p+=u==12;e.m+=u==1&&v==2;e.q+=u==8&&v==4;
 }return e;
}
bool trip(const W& x,int k){return x[k]==12&&x[(k+x.size()-1)%x.size()]==2&&x[(k+1)%x.size()]==1;}
int main(int argc,char**argv){
 assert(argc==2);
 string root=string(argv[1])+"/",id,law,word,row;
 ifstream f(root+"cases"),p(root+"pulse.csv");int T,flag;
 int small=0,sites=0,hits=0,rows=0,classes=0;
 getline(p,row);
 ofstream o(root+"pulse_bounds.csv");
 ofstream tr(root+"extended.csv");
 tr<<"ray,m,j,L,S,M,P,Q,K1,K2,unsorted_pairs\n";
 o<<"ray,m,first_return,first_count,acts_1_256,last_seen_1_256,first_K1_zero,acts_until_K1_zero,final_observed,oriented_K1_remaining,last_hit,mode\n";
 while(f>>id>>law>>word>>T>>flag){
    W w;for(char c:word)w+=B(strchr(digits,c)-digits);
    if(id!="big"){
       if(find(w.begin(),w.end(),12)==w.end()||acts(w).m||invs(w).d)continue;
       small++;
       int expected=0;
       for(int i=0;i<(int)w.size();i++)if(w[i]==12){
         sites++;int pred=trip(w,i);expected+=pred;
         auto y=global(w,i);auto a=acts(y),b=acts(edge(y));
         assert(!a.s&&!a.m&&!b.m&&b.s==pred);
       }
       hits+=expected;
       auto y=global(w);auto a=acts(y),b=acts(edge(y));
       assert(!a.s&&!a.m&&!b.m&&b.s==expected);
       continue;
    }
    for(int sign:{1,-1}){
     auto x=sign==1?w:flip_start(w);
     int t=0;
     for(int m:{100,128,150,192,201,256}){
       bool extra=m==150||m==201;
       while(t<m){x=edge(x);t++;}
       assert(invs(x).d==0&&!acts(x).m);
       int expected=0;for(int k=0;k<(int)x.size();k++)expected+=trip(x,k);
       for(string branch:{"normal","skipI","wait"}){
         if(extra&&branch!="skipI")continue;
         auto y=x;int last_hit=-1;
         int first=-1,amt=0,total=0,last=-1,ex=0,bound=-1;
         int rem=-1,stop=-1;
         for(int j=0;j<=2048;j++){
            Bits e=acts(y);
            if(!extra&&j<=256){
               int r,at,tm,n,s,m1,p2,q,c1,c2,ok;char mode[32];
               assert(getline(p,row));
               assert(sscanf(row.c_str(),"%d,%d,%31[^,],%d,%d,%d,%d,%d,%d,%d,%d,%d",&r,&at,mode,&tm,&n,&s,&m1,&p2,&q,&c1,&c2,&ok)==12);
               assert(sign==r&&at==m&&branch==mode&&tm==j+m&&n==(int)y.size()&&ok);
               Bits u=sign==1?e:Bits{e.p,e.q,e.s,e.m};
               assert(u.s==s&&u.m==m1&&u.p==p2&&u.q==q&&c1==64464&&c2==68117);
               rows++;
            }
            if(branch=="skipI"&&j){
              assert(e.p>0&&e.m==0);
              K h=invs(y);rem=h.a;
              tr<<sign<<','<<m<<','<<j<<','<<y.size()<<','<<e.s<<','<<e.m<<','<<e.p<<','<<e.q<<','<<h.a<<','<<h.b<<','<<h.d<<'\n';
              if(!h.a&&bound<0)bound=j;
              if(j==1)assert(!e.s);
              if(j==2)assert(e.s==expected);
              if(e.s){
                if(first<0){first=j;amt=e.s;}
                if(j<=256){last=j;total+=e.s;}
                ex+=e.s;last_hit=j;
              }
              if(bound>=0)assert(!e.s);
            }
            stop=j;
            if(j>=256&&(branch!="skipI"||bound>=0))break;
            if(j==0&&branch=="skipI")y=global(y);
            else if(j>0||branch!="wait")y=edge(y);
         }
         if(branch=="skipI"){
            classes++;
            o<<sign<<','<<m<<','<<first<<','<<amt<<','<<total<<','<<last<<','<<bound<<','<<(bound<0?-1:ex)<<','<<stop<<','<<rem<<','<<last_hit<<','<<(extra?"holdout":"initial")<<'\n';
            o.flush();
         }
       }
     }
    }
 }
 assert(classes==12&&!getline(p,row));
 cout<<"projected small sorted words="<<small<<" local sites="<<sites<<" local hits="<<hits<<" named pulse frames checked="<<rows<<" errors=0\n";
}
