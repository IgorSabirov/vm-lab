// Independent passive tags. Relative indices are independent of the dense engine.
#include <cstdio>
#include <array>
#include <vector>
#include <string>
using namespace std;
struct Port{int c=0,id=-1;};
struct Site{Port a,b;};
using Ring=vector<Site>;
int ms(const Site &z){
 int a=z.a.c,b=z.b.c;
 return (a&1)+2*(a&2)+2*(b&1)+4*(b&2);
}
Ring I(const Ring &x){
 int n=x.size(); Ring y; y.reserve(2*n); Port q{};
 for(int i=0;i<n;i++){
   auto z=x[i],r=x[(i+1)%n];int m=ms(z),next=ms(r),p=ms(x[(i+n-1)%n]);
   if(m==3){y.push_back({z.a,q}); y.push_back({q,z.b});}
   else if(m==12){y.push_back({q,z.b}); y.push_back({z.a,q});}
   else if(m==1&&next==2)y.push_back({z.a,r.b});
   else if(m==8&&next==4)y.push_back({r.a,z.b});
   else if(!(p==1&&m==2)&&!(p==8&&m==4))y.push_back(z);
 }
 return y;
}
void Q(Ring &x,int s){
 Port tmp;
 if(s>0){tmp=x[0].a; for(size_t i=1;i<x.size();i++)x[i-1].a=x[i].a;x.back().a=tmp;}
 else{tmp=x.back().a;for(int i=(int)x.size()-1;i>=1;i--)x[i].a=x[i-1].a;x[0].a=tmp;}
}
void L(Ring &x,int s){
 for(auto &z:x){
  if(z.a.c&&z.b.c){
    z.a.c=(z.a.c+2+s)%3+1;z.b.c=(z.b.c+2+s)%3+1;
  }else{
    for(Port *p:{&z.a,&z.b})if(p->c==1||p->c==2)p->c=3-p->c;
  }
 }
}
int main(){
 puts("d,time,permutation,subset,inputs,all_tags_pass,tag_pass,tag_total,first_failure,initial_ab,observed_ab,expected_ab");
 string alpha="679BDEF";
 for(int n=49,d=2;d<=5;d++,n*=7)for(int time:{-23,26}){
   int total[2]={},ok[2]={},hits[2]={};
   string fail[2],start[2],seen[2],want[2];
   for(int k=0;k<n;k++){
    int j=k,A=0,B=0; Ring z;string w,init;
    for(int i=0;i<d;i++){
     auto key=alpha[j%7];j/=7; w+=key;
     int m=key<='9'?key-'0':key-'A'+10;
     int a=(m&1)+((m>>1)&2),b=((m>>1)&1)+((m>>2)&2);
     A|=1<<a; B|=1<<b;init+=char('0'+a);init+=char('0'+b);
     z.push_back({});z.push_back({{1},{2}});z.push_back({{a,2*i},{b,2*i+1}});z.push_back({{2},{1}});
    }
    int r=bool(A&B&6);total[r]++;
    for(int t=0;t<abs(time);t++){
      if(time>0){z=I(z);Q(z,1);L(z,1);}
      else{L(z,-1);Q(z,-1);z=I(z);}
    }
    string out(2*d,' '),expected;
    for(auto u:z)for(auto p:{u.a,u.b})if(p.id>=0)out[p.id]='0'+p.c;
    for(int i=0;i<2*d;i++){
       expected+=char('1'+(init[i]-'1'+time+30)%3);
       hits[r]+=expected[i]==out[i];
    }
    if(expected==out)ok[r]++;
    else if(fail[r].empty()){fail[r]=w;start[r]=init;seen[r]=out;want[r]=expected;}
   }
   for(int r:{0,1})printf("%d,%d,%s,%s,%d,%d,%d,%d,%s,%s,%s,%s\n",d,time,time<0?"231":"312",r?"exit":"stable",total[r],ok[r],hits[r],2*d*total[r],fail[r].c_str(),start[r].c_str(),seen[r].c_str(),want[r].c_str());
 }
}
