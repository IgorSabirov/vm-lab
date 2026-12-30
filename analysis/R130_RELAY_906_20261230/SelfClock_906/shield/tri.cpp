#include <bits/stdc++.h>
using namespace std;
using U=uint64_t;
using W=vector<unsigned short>;
int A(int c){return c&255;}
int B(int c){return c>>8;}
int v(int a,int b){return a|(b<<8);}
int ca(int m){return (m&1)+((m&4)>>1);}
int cb(int m){return ca(m>>1);}
int cc(int x,bool h,int s){
 int a=x&3;
 if(!a)return 0;
 if(h)return (x^a)|(1+(a+(s==1?0:1))%3);
 return (x^a)|(a==3?3:3-a);
}
void QL(W&w,int s){
 if(s==1){int a=A(w[0]);for(int i=0;i<w.size();i++)w[i]=v(i+1<w.size()?A(w[i+1]):a,B(w[i]));}
 for(auto&x:w)x=v(cc(A(x),B(x),s),cc(B(x),A(x),s));
 if(s<0){int a=A(w.back());for(int i=w.size()-1;i>=0;i--)w[i]=v(i?A(w[i-1]):a,B(w[i]));}
}
int merge(int x,int y){
 return (A(x)&3)==1&&!B(x)&&!A(y)&&(B(y)&3)==1?1:
        (B(x)&3)==2&&!A(x)&&!B(y)&&(A(y)&3)==2?2:0;
}
// At most one crossing at each B on each step.
// Six bits store i+1 for A_i in the field of this B, zero for silence.
U mark(int x){return U(1+(A(x)>>2)) << (6*(B(x)>>2));}
U step(W&w,int s){
 if(s<0)QL(w,s);
 if(merge(w.back(),w.front()))rotate(w.begin(),w.end()-1,w.end());
 W z;z.reserve(w.size()+4);U events=0;
 for(int i=0;i<w.size();i++){
    int x=w[i],a=A(x)&3,b=B(x)&3,k=i+1<w.size()?merge(x,w[i+1]):0;
    if(k){
       x|=w[++i];if(k==(s>0?2:1))events|=mark(x);z.push_back(x);continue;
    }
    if(a*b&&!(a==b&&a==(s>0?2:1)))events|=mark(x);
    if(a==b&&a==1){z.push_back(A(x));z.push_back(x&65280);}
    else if(a==b&&a==2){z.push_back(x&65280);z.push_back(A(x));}
    else z.push_back(x);
 }
 if(s>0)QL(z,s);w.swap(z);return events;
}
struct Seed{
 string label;W w;
 U ev;
};
vector<Seed> q;
int m,H,merged,sec;
long long countsteps;
string base[3]={"491550","495550","494550"};
void get(string x) {
 if(x.size()<m) {for(char c:string("UVW"))get(x+c);return;}
 W g;int ai=0,bi=0;
 for(char c:x)for(char ch:base[c-'U']){
    int mask=ch-'0',a=ca(mask),b=cb(mask);
    g.push_back(v(a?4*ai+a:0,b?4*bi+b:0));if(a)ai++;if(b)bi++;
 }
 q.push_back({x,g,0});
}
void run(int a,int b,int t){
 if(a+1==b){cerr<<m<<","<<q[a].label<<","<<count(q[a].label.begin(),q[a].label.end(),'W')<<","<<t-1<<"\n";merged++;sec=max(sec,t-1);return;}
 if(t==H){cout<<"residue "<<m<<" "<<t<<" "<<b-a;for(int i=a;i<b;i++)cout<<" "<<q[i].label;cout<<endl;return;}
 for(int j=a;j<b;j++){q[j].ev=step(q[j].w,1);countsteps++;}
 sort(q.begin()+a,q.begin()+b,[](const Seed&a,const Seed&b){return tie(a.ev,a.label)<tie(b.ev,b.label);});
 for(int i=a,j;i<b;i=j){
   for(j=i+1;j<b&&q[i].ev==q[j].ev;j++);
   if(t==16){bool b=q[i].label.find("W")==string::npos;
      for(int k=i+1;k<j;k++)for(int n=0;n<m;n++)assert((q[i].label[n]=='W')==(q[k].label[n]=='W'));
      if(b){assert(j-i==(1<<m));continue;}
   }
   run(i,j,t+1);
 }
}
int main(int argc,char**argv){
 assert(argc==3);
 int high=atoi(argv[1]);H=atoi(argv[2]);assert(1<=high&&high<=10&&H>=17);
 cerr<<"m,word,num_W,first_singleton_zero_based\n";
 for(m=1;m<=high;m++){
   merged=sec=countsteps=0;
   q.clear();get("");
   run(0,q.size(),0);assert(merged==int(q.size())-(1<<m));cout<<"summary "<<m<<" "<<q.size()<<" "<<merged<<" "<<sec<<" "<<countsteps<<endl;
 }
}
