// Compare exact prefixes. The same marked copies carry their names through reflection.
#define main make_cache
#include "mirror.cpp"
#undef main
bool mirror=false;
struct Candidate{ int i,r,b; };
struct Pivot{ array<unsigned char,2*F> key;int i,r;bool tags; };
struct Full{ array<unsigned char,2*H> key;Candidate c; };
struct Worst{int d=-1; Candidate a{},b{};};
int dy(uint32_t a,int mode,int root){
 int x=(a>>(mirror?8:5))&7,z=(a>>(mirror?5:8))&7;
 return (a&7)*2+(mode==0?!!x:mode==1?!!z:mode==2?!!(x|z):((x>>((root+2)%3))&1));
}
string repr(Candidate c,bool rev){
 const State z=v[c.i].origin.convert(mirror,mirror);
 string w=rev?z.convert(1,1).word():z.word();int j=z.x[c.r];
 if(rev)j=(z.n-j)%z.n;
 return w.substr(j)+w.substr(0,j);
}
int main(int argc,char **argv){
 mirror=argc>1;
 v.resize(1051254);
 ifstream cache(mirror?"reflected.bin":"cache.bin",ios::binary);cache.read((char*)v.data(),sizeof(Rec)*v.size());assert(cache);
 ofstream bounds(mirror?"reflected_radii.csv":"radii.csv"),wit(mirror?"reflected_witnesses.csv":"witnesses.csv");
 bounds<<"limit,target,second,tagged_E,in_U,total,h13,h31\n";
 wit<<"limit,mode,E,q,first_time,first_word,b1,second_word,b2,Jfirst,Jsecond\n";
 for(int mode=0;mode<4;mode++){
   bool marked=mode==3;
   Worst w[2][2][10];
   vector<Pivot> a;a.reserve(marked?3153654:v.size());
   int C[10]={},U[10]={};
   for(int i=0;i<(int)v.size();i++){
    auto &z=v[i];
    int n=z.origin.n;
    for(int r=0;r<(marked?z.roots:1);r++){
     Pivot x{{},i,r,false};int seen=0;
     for(int j=0;j<2*F;j++){
      uint32_t f=z.bits[j];x.key[j]=dy(f,mode,r);if(marked)for(int h=0;h<3;h++)if((f>>(11+(mirror?3*h+r:3*r+h)))&1)seen|=1<<h;
     }
     x.tags=__builtin_popcount(seen)>=2;
     a.push_back(x);C[n]++;U[n]+=!z.per;
    }
   }
   assert((int)a.size()==(marked?3153654:1051254));
   for(int n=1;n<=9;++n){C[n]+=C[n-1];U[n]+=U[n-1];}
   assert(U[9]==(marked?3081150:1027056));
   sort(a.begin(),a.end(),[](const Pivot&x,const Pivot&y){return x.key<y.key;});
   int processed=0;
   for(int i=0,j;i<(int)a.size();i=j){
    j=i+1;while(j<(int)a.size()&&a[j].key==a[i].key)++j;
    if(j==i+1&&(!marked||a[i].tags))continue;
    processed+=j-i;
    for(int e=0;e<=marked;++e)for(int q=0;q<=1;++q){
     if(!e&&j==i+1)continue;
     vector<Full> y;
     y.reserve((j-i)*(e?3:1));
     for(int k=i;k<j;k++){
      auto& u=a[k];auto& d=v[u.i];int r=u.r;
      int k0=0;
      if(!mirror){while(k0<3&&d.origin.x[k0+3]<d.origin.x[r])++k0;}
      else{
       // On J(X), read the first A from B_r in the reversed direction.
       int a=d.origin.x[3+r],n=d.origin.n,best=n;
       for(int h=0;h<3;h++){int dist=(a-d.origin.x[h]+n)%n;if(dist<best){best=dist;k0=h;}}
      }
      for(int b=0;b<(e?3:1);++b){
       int col=(k0+2-b)%3;
       Full x{{},{u.i,r,b}};
       for(int t=0;t<2*H;t++){
        auto f=d.bits[t];
        int bit=(f>>(3+q))&1;if(e)bit^=(f>>(11+(mirror?3*col+r:3*r+col)))&1;
        x.key[t]=2*dy(f,mode,r)+bit;
       }
       y.push_back(x);
      }
     }
     sort(y.begin(),y.end(),[](const Full&x,const Full&y){
       if(x.key!=y.key)return x.key<y.key;
       return tie(x.c.i,x.c.r,x.c.b)<tie(y.c.i,y.c.r,y.c.b);
     });
     for(int n=6;n<=9;n++){
       const Full *prev=nullptr;auto& best=w[e][q][n];
       for(auto& z:y)if(v[z.c.i].origin.n<=n){
        if(prev&&(!v[z.c.i].per||!v[prev->c.i].per)){
         int t=0;while(t<2*H&&prev->key[t]==z.key[t])t++;
         if(t>best.d)best={t,prev->c,z.c};
        }
        prev=&z;
       }
     }
    }
   }
   cerr<<"mode "<<mode<<" fully expanded "<<processed<<endl;
   const string name[]={"Y_A","Y_B","Y_sym","Y_A2"};
   const string swap[]={"Y_B","Y_A","Y_sym","Y_B2"};
   for(int e=0;e<=marked;e++)for(int n=6;n<=9;n++){
    int h[2];
    for(int q=0;q<2;++q){
      auto x=w[e][q][n];assert(x.d>=2*F&&x.d<2*H);
      h[q]=x.d/2+1;
      wit<<n<<','<<(mirror?swap[mode]:name[mode])<<','<<e<<','<<(q?31:13)<<','<<(x.d%2?-h[q]:h[q]-1)<<','
         <<repr(x.a,0)<<','<<x.a.b<<','<<repr(x.b,0)<<','<<x.b.b<<','<<repr(x.a,1)<<','<<repr(x.b,1)<<'\n';
    }
    bounds<<n<<','<<(e?"all_labels":marked?(mirror?"anchor_B":"anchor_A"):"anonymous")<<','<<(mirror?swap[mode]:name[mode])<<','<<(e?(mirror?"E20_XOR":"E02_XOR"):"none")<<','
          <<U[n]*(e?3:1)<<','<<C[n]*(e?3:1)<<','<<h[0]<<','<<h[1]<<'\n';
   }
 }
}
