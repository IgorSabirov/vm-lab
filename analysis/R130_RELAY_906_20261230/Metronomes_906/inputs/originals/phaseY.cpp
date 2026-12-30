#define NO_MAIN
#include "compare.cpp"
// Forward Y. The second path counts only exits in mask 3.
// It uses the pre-I origin and keeps B at its current index under Q.
int main(int argc,char**argv){
 constexpr int T=256;auto zlist=inputs(0);
 ofstream file(string(argv[1])+"/phaseY.csv");
 file<<"word,p,q,endL,passes,holds,triples,exact,all_pairs_with_triples\n";
 i64 ne=0,n0=0,nt=0,nc=0;
 for(string z:zlist){
   int p=0,q=0,n=z.size(),exitCount=0,holdCount=0;
   u init[CAP],work[CAP];u*x=init,*y=work;
   for(int i=0;i<n;i++){int m=z[i]-48;x[i]=m+((m&1)?(++p<<4):0)+((m&2)?(++q<<8):0);}
   int P=p*q;Clock C[81];int held[81]={};
   for(int t=0;t<T;t++){
     int len=0;int following=0;
     for(int j=0;j<n;j++){
        int m=x[j]&15;
        if(m==0||m==1||m==2){y[len++]=x[j];continue;}
        assert(m==3||m==12);
        int id=(((x[j]>>4)&15)-1)*q+(x[j]>>8)-1;
        if(m==3){
          if(t)assert(held[id]==t);
          C[id].add(t,2*P);exitCount++;
          y[len++]=x[j]&AM;y[len++]=x[j]&BM;
        }else{
          held[id]=t+1;holdCount++;following++;
          y[len++]=x[j]&BM;y[len++]=x[j]&AM;
        }
     }
     n=len;y[n]=y[0];
     int next3=0;
     for(int j=0;j<n;j++){
        int m=(y[j]&BM)+(y[j+1]&AM);
        if((m&15)==3)m+=9;
        else if((m&15)==12){m-=9;next3++;}
        x[j]=m;
     }
     x[n]=x[0];for(int j=0;j<n;j++)assert(!merge(x[j]&15,x[j+1]&15));
     assert(next3==following);
   }
   int tt=0,eq=0,ea=0;
   for(int i=0;i<P;i++){tt+=C[i].trip;eq+=C[i].eq;ea+=C[i].trip>0;}
   assert(tt==eq&&n==int(z.size())+exitCount+holdCount);
   file<<z<<','<<p<<','<<q<<','<<n<<','<<exitCount<<','<<holdCount<<','<<tt<<','<<eq<<','<<ea<<'\n';
   nt+=tt;ne+=exitCount;n0+=holdCount;nc+=ea;
 }
 cerr<<"Y totals "<<ne<<' '<<n0<<' '<<nt<<' '<<nc<<'\n';
}
