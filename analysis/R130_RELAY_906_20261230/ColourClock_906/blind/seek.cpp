#include <bits/stdc++.h>
using namespace std;
using U=uint64_t;
using W=vector<unsigned short>;
int A(int c){return c&255;}
int B(int c){return c>>8;}
int v(int a,int b){return a|(b<<8);}
int ca(int m){return (m&1)+((m&4)>>1);}
int cb(int m){return ca(m>>1);}
int mv(int a,int b){return (a&1)+((a&2)<<1)+((b&1)<<1)+((b&2)<<2);}
string word(const W&w){string t;for(int i:w)t+="0123456789ABCDEF"[mv(A(i),B(i))];return t;}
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
U mark(int x){return 1ULL<<((A(x)>>2)*8+(B(x)>>2));}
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
struct seed{
 string start;W f,b;U a,d;
 seed(const W&w):start(word(w)),f(w),b(w){}
};
int n,H;long long rows=0,same=0,alive=0,steps=0;vector<seed> trial;
void solve(int l,int r,int depth){
 if(r==l+1)return;
 if(depth==H){
    same+=r-l;bool grows=false;
    for(int j=l;j<r;j++)if(trial[j].f.size()>n+3&&trial[j].b.size()>n+3)grows=true;
    if(grows){alive++;for(int i=l;i<r;i++)cout<<trial[i].start<<":"<<trial[i].f.size()<<"/"<<trial[i].b.size()<<" ";cout<<"\n";}return;
 }
 for(int i=l;i<r;i++){
    auto&t=trial[i];t.a=step(t.f,1);t.d=step(t.b,-1);steps++;
 }
 sort(trial.begin()+l,trial.begin()+r,[](const seed&a,const seed&b){return tie(a.a,a.d)<tie(b.a,b.d);});
 for(int i=l,j;i<r;i=j){
    for(j=i+1;j<r&&trial[i].a==trial[j].a&&trial[i].d==trial[j].d;j++);
    if(j>i+1)solve(i,j,depth+1);
 }
}
void create(W&w,int j,int occ){
 if(j==w.size()){
   trial.emplace_back(w);rows++;return;
 }
 int g=(occ>>(j*2))&3;
 for(int a=(g&1)?1:0;a<=((g&1)?3:0);a++)for(int b=(g&2)?1:0;b<=((g&2)?3:0);b++){
    w[j]=v(a?4*j+a:0,b?4*j+b:0);create(w,j+1,occ);
 }
}
int main(int argc,char**argv){
 H=atoi(argv[3]);for(n=atoi(argv[1]);n<=atoi(argv[2]);n++){
   rows=same=alive=steps=0;
   for(int occ=1;occ<(1<<(2*n));occ++){
      int a=0,b=0;bool ok=1;
      for(int i=0;i<n;i++){
         int u=occ>>(i*2)|((occ&((1<<(i*2))-1))<<((n-i)*2));
         if(u<occ){ok=0;break;}
         a+=u&1;b+=(u>>1)&1;
      }
      if(!(ok&&a&&b))continue;
      W w(n);trial.clear();create(w,0,occ);solve(0,trial.size(),0);
   }
   cerr<<n<<" "<<rows<<" "<<same<<" "<<alive<<" "<<steps<<endl;cout.flush();
 }
}
