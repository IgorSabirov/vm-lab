#define main survey_entry
#include "survey.cpp"
#undef main
int main(){
 ifstream in("out/single.csv");ofstream out("out/controls.csv");
 string line;getline(in,line);
 out<<"word,sign,period,first_slip,code,seen,phase,totals\n";
 while(getline(in,line)){
  replace(line.begin(),line.end(),',',' ');istringstream is(line);
  string w,v;int s,m,l,flags;is>>w>>s>>m>>l>>flags>>v;if(m)continue;
  State z;z.n=w.size();int ia=0,ib=0;
  for(int k=0;k<z.n;k++){
   int m=stoi(w.substr(k,1),nullptr,16);
   int a=(m&1)+((m&4)>>1),b=((m&2)>>1)+((m&8)>>2);
   z.x[k]={a?4*(ia++)+a:0,b?4*(ib++)+b:0};
  }
  assert(ia==3&&ib==3&&z.word()==w);
  State x;x.n=z.n;copy(z.x,z.x+z.n,x.x);Record r;int u=0,t=-1;bool exact=true,isphase=true;int seen=0,totals=0;
  for(int j=0;j<3072;j++){
   int before=x.n;
   x.step(s,r,j);
   if(j>=1024){
    int Y=0;
    for(int i=6;i<9;++i)if(r.last[i]==j)Y|=(r.prev[i]/4>=2&&(r.prev[i]&1));
    for(int b=0;b<3;++b)if(r.last[b]==j){
      int a=r.prev[b]/4;seen|=1<<b;++totals;
      exact&=(int(a==1)==s*(x.n-before)&&int(a==3)==Y);
      isphase&=a==3-b;
    }
   }
   if(x.n==z.n){
      int a=0;while(a<z.n&&x.x[a].a!=z.x[0].a)a++;
      if(a<z.n){
        bool all=true;
        for(int k=0;k<x.n;k++){
          Cell c=x.x[(a+k)%x.n];all&=c.a==z.x[k].a&&c.b==z.x[k].b;
        }
        if(all){u=j+1;break;}
      }
   }
   if(j>=128&&r.latest>=128){t=j;break;}
  }
  out<<w<<","<<s<<","<<u<<","<<t<<","<<exact<<","<<seen<<","<<isphase<<","<<totals<<"\n";
 }
}
