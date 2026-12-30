#define main survey_entry
#include "survey.cpp"
#undef main
// Expanded window. Test the ternary coincidence directly along A0, independently of other lines.
int main(){
 ofstream data("out/expanded.csv"),cand("out/targets.csv");
 data<<"N,sign,words,six,one,exact,canonical,short\n";
 cand<<"word,sign,six,one,exact,canonical,colour_table,first_table,last_change,L\n";
 for(int n=3;n<=6;n++){
 int cnt[2][6]{};
 for(int i=1;i<n;i++)for(int j=i+1;j<n;j++)for(int k=0;k<n;k++)for(int l=k+1;l<n;l++)for(int m=l+1;m<n;m++){
  for(int t=0;t<729;t++){
    State z;z.n=n;fill(z.x,z.x+n,Cell{0,0});int v=t;
    auto c1=[&](){int a=v%3;v/=3;return a+1;};
    z.x[0].a=c1();z.x[i].a=4+c1();z.x[j].a=8+c1();z.x[k].b=c1();z.x[l].b=4+c1();z.x[m].b=8+c1();
    for(int s:{1,-1}){
      State x;x.n=n;copy(z.x,z.x+n,x.x);Record r;auto&u=cnt[s<0];u[0]++;
      bool same=true,canonical=true;
      for(int d=0;d<320;d++){
        int before=x.n;
        x.step(s,r,d);
        if(d<192)continue;
        int Y=0;
        for(int h=6;h<9;++h)if(r.last[h]==d)Y|=(r.prev[h]/4>=2&&(r.prev[h]&1));
        for(int b=0;b<3;++b)if(r.last[b]==d){
          int a=r.prev[b]/4;
          same&=(int(a==1)==s*(x.n-before)&&int(a==3)==Y);
          canonical&=a==3-b;
        }
      }
      if(*min_element(r.last,r.last+9)<192){u[5]++;continue;}
      bool six=latin(r.prev)&&r.lastchange<192,wire=one(r)&&r.latest<192,pass=wire&&same;
      u[1]+=six;u[2]+=wire;u[3]+=pass;u[4]+=pass&&canonical;
      if(six||pass){
        cand<<z.word()<<","<<s<<","<<six<<","<<wire<<","<<pass<<","<<(pass&&canonical)<<",";
        for(auto y:r.prev)cand<<"0123456789ABCDEF"[y];
        cand<<",";for(auto y:r.prefix)cand<<"0123456789ABCDEF"[y];
        cand<<","<<r.lastchange<<","<<x.n<<"\n";
      }
    }
  }
 }
 for(int s:{1,-1}){data<<n<<","<<s;for(int x:cnt[s<0])data<<","<<x;data<<"\n";}data.flush();cand.flush();
 }
}
