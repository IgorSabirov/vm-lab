// Independent lower row implementation and complete ordered CSV comparison.
#include <algorithm>
#include <array>
#include <cassert>
#include <fstream>
#include <iostream>
#include <map>
#include <string>
#include <vector>
using namespace std;
#ifdef NDEBUG
#error Please enable assertions
#endif
int n;
inline int X(int w,int i){return (w>>(4*((n-1-i+n)%n)))&15;}
int rot(int w){return ((w<<4)&((1<<(4*n))-1))|(w>>(4*(n-1)));}
int canon(int w){int z=w;for(int j=1;j<n;j++){w=rot(w);z=min(z,w);}return z;}
int mu(int w){return ((w&0x55555)<<1)|((w&0xAAAAA)>>1);}
int U(int w){int z=0;for(int i=0;i<n;i++)z=z*16+X(w,-i);return z;}
int Q(int w,int sign=1){int z=0;for(int i=0;i<n;i++)z=z*16+((X(w,i)&10)|(X(w,i+sign)&5));return z;}
int type(int x){return (x&3)==3;}
int e(int w,int i){return type(X(w,i-1))-type(X(w,i+1));}
int D(int w,int sign=1){
    int z=0;
    for(int i=0;i<n;i++){
        int x=X(w,i),d=e(w,i)*sign;
        if(d && ((x&3)==1 || (x&3)==2)){
            int a=x&1,b=1-a,h=(x>>(2+b))&1,u=(x>>(2+a))&1;
            // Phase from (a,u): 00,10,11,01; either orientation toggles one bit.
            if((d==1)==(a==u)) a^=1;
            else u^=1;
            x=a?(1+4*h+8*u):(2+8*h+4*u);
        }
        z=z*16+x;
    }
    return z;
}
int F(int w){return Q(D(w));}
int B(int w){return D(Q(w,-1),-1);}
int J(int w){return Q(U(w));}
int K(int w){return D(mu(w),-1);}
int P(int w){return w&~((w&0x33333)<<2);}
struct Charges{
 int m=0,c=0,r=0,h=0,phi=0,hit=0,pi=0;
 int Z()const{return c-r;}
 Charges(int w){
    for(int i=0;i<n;i++){
        int x=X(w,i),y=X(w,i+1),a=x&1,b=(x>>1)&1,s=x>>3,t=(x>>2)&1;
        m+=a+b;r+=t+s;h+=a*t+b*s;
        c+=a*((y>>1)&1)*(b+(y&1));phi+=(b-a)*e(w,i);
        if(e(w,i) && a!=b)hit+=2*(a*s+b*t)-1;
        pi^= int(bool(a||t))^(a*b*((y>>1)&1));
    }
 }
};
string word(int w,bool occ=false){string s;for(int i=0;i<n;i++)s+=occ?char('0'+!!X(w,i)):"0123456789ABCDEF"[X(w,i)];return s;}
int main(int argc,char**argv){
 assert(argc==2);ifstream in(argv[1]);string row;
 assert(getline(in,row)&&row=="n,word,F,P,M,C,R,H,dC,dR,support,support_F,T,T_rot");
 cout<<"n,inputs,D_changes_Z,Q_changes_Z,F_changes_C,DQ_ne_QD,muFmu_ne_B,muFmu_ne_B_mod_rotation,D2_nonid,D_delta_minus2,D_delta_minus1,D_delta0,D_delta1,D_delta2,Pi1,Pi_flip_reflection,reverse_D_only_breaks_Z,swapped_order_breaks_Z,exact_csv_matches\n";
 for(n=1;n<=5;n++){
    int size=1<<(n*4),dZ=0,qZ=0,cc=0,nc=0,me=0,mc=0,d2=0,npi=0,flip=0,rc=0,so=0;
    vector<int> step(size),period(size),relative(size);
    for(int w=0;w<size;w++)step[w]=F(w);
    for(int w=0;w<size;w++)if(!period[w]){
        int x=w,t=0,h=0;do{x=step[x];t++;if(!h&&canon(x)==canon(w))h=t;assert(t<=size);}while(w!=x);
        assert(h && t%h==0);
        do{assert(!period[x]);period[x]=t;relative[x]=h;x=step[x];}while(w!=x);
    }
    map<int,int> hist;
    for(int w=0;w<size;w++){
        int d=D(w),q=Q(w),f=step[w],b=B(w),j=J(w),k=K(w),z=mu(U(w));
        Charges a(w),ad(d),aq(q),af(f),ap(P(w)),aj(j),az(z),ak(k);
        assert(ad.Z()-a.Z()==a.hit && ad.phi==a.hit && aq.Z()-a.Z()==-a.phi);
        assert(a.m==af.m&&a.h==af.h&&a.Z()==af.Z()&&a.pi==af.pi&&a.pi==ap.pi);
        assert(aj.Z()==a.Z()&&aj.pi==a.pi&&az.Z()==a.Z()&&ak.Z()==a.Z());
        assert((az.pi^a.pi)==((a.m+a.h+a.Z()+64)%2)&&ak.pi==az.pi);
        assert(P(f)==step[P(w)]&&ap.Z()==a.Z()+a.h);
        assert(mu(D(mu(w)))==D(w,-1)&&D(D(D(d)))==w);
        assert(B(f)==w&&F(b)==w&&J(j)==w&&J(step[j])==b);
        assert(K(k)==w&&K(step[k])==rot(b)&&step[z]==rot(mu(U(f))));
        int mm=mu(step[mu(w)]);
        ++hist[ad.Z()-a.Z()];dZ+=a.Z()!=ad.Z();qZ+=a.Z()!=aq.Z();cc+=a.c!=af.c;
        nc+=D(q)!=f; me+=mm!=b;mc+=canon(mm)!=canon(b);d2+=D(d)!=w;
        npi+=a.pi;flip+=a.pi!=az.pi;
        rc+=Charges(Q(D(w,-1))).Z()!=a.Z();so+=Charges(D(q)).Z()!=a.Z();
        string reference=to_string(n)+","+word(w)+","+word(f)+","+word(P(w));
        for(int i:{a.m,a.c,a.r,a.h,af.c-a.c,af.r-a.r})reference+=","+to_string(i);
        reference+=","+word(w,true)+","+word(f,true)+","+to_string(period[w])+","+to_string(relative[w]);
        if(!getline(in,row)||row!=reference){cerr<<"Mismatch for "<<word(w)<<" computed "<<reference<<" source "<<row<<"\n";return 1;}
    }
    cout<<n;for(int v:{size,dZ,qZ,cc,nc,me,mc,d2,hist[-2],hist[-1],hist[0],hist[1],hist[2],npi,flip,rc,so,size})cout<<","<<v;
    cout<<endl;
 }
 assert(!getline(in,row)&&in.eof());
}
