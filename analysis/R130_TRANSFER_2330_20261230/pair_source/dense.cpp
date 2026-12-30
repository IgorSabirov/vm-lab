// Direct stepping, no idle time jumps. One extra tagged trace and block-bound census.
#define NO_MAIN
#include "census.cpp"
ofstream loge,log_states,bo;
void checkseq(string z,int s,int T,bool record, int a0=0,int period=0,int inc=0){
 int p,q;Ring x=init(z,p,q),tmp;setlaw('G',s);
 int anchor=a0,c=0;vector<int> lens;
 for(int t=0;t<=T;t++){
   int n=x.size();lens.push_back(n);
   if(s<0)stream(x,-1);
   if(record&&t==anchor){
     log_states<<z<<','<<s<<','<<c<<','<<t<<','<<n;
     int u=0;for(int j=0;j<n;j++)if(x[j].b==0)u=j;
     for(int i=0;i<p+q;i++){
       for(int j=0;j<n;j++)if(i<p?x[j].a==i:x[j].b==i-p){
         int m=x[j].m/(i<p?1:2);log_states<<','<<(s*(j-u)+n)%n<<','<<((m&1)+((m>>1)&2));
       }
     }
     log_states<<'\n';anchor+=period+c*inc;c++;
   }
   if(t==T)break;
   if(record&&t>=a0)for(auto&u:x)if(u.a>=0&&u.b>=0){
     loge<<z<<','<<s<<','<<t<<','<<u.a<<','<<u.b<<','<<hexit[u.m]<<'\n';
   }
   int a,b;geom(x,tmp,a,b);if(s>0)stream(x,1);
 }
 if(!record) {
   int gain=lens[lens[0]]-lens[0],K=p*q*(s>0?1:2),best=-INT_MAX,full=0,hit=0,check=0;
   for(int t=0;t<T;t++){
     int high=min(T,t+lens[t]);
     if(high==t+lens[t]){full++;hit+=lens[high]-lens[t]==K;}
     for(int j=t+1;j<=high;j++){best=max(best,lens[j]-lens[t]);check++;}
   }
   assert(best<=K);
   bo<<z<<','<<s<<','<<K<<','<<gain<<','<<T<<','<<full<<','<<hit<<','<<check<<','<<best<<'\n';
 }
}
int main(int argc,char**argv){
 string dir=argv[1];ifstream a(dir+"/anchors.txt");int s,m,b,d;string z;
 loge.open(dir+"/dense_events.csv");log_states.open(dir+"/dense_states.csv");bo.open(dir+"/bounds.csv");
 loge<<"word,sign,t,A,B,mask\n";log_states<<"word,sign,k,t,L,then_position_color_pairs_A_then_B\n";
 bo<<"word,sign,K,first_gain,T,full_windows,attained,all_windows,max_gain\n";
 while(a>>z>>s>>m>>b>>d)checkseq(z,s,m+3*b+3*d,true,m,b,d);
 ifstream r(dir+"/runs.csv");string row;getline(r,row);
 while(getline(r,row)){int i=row.find(',');if(row[i+1]=='G')checkseq(row.substr(0,i),row[i+3]=='1'?1:-1,256,false);}
 for(int n=1;n<=4;n++)for(int i=0;i<(1<<(4*n));i++){
   z="";for(int j=0;j<n;j++)z+=hexit[(i>>(4*j))&15];
   for(int dir:{1,-1})checkseq(z,dir,32,false);
 }
 for(int d=1;d<=8;d++)for(int sign:{1,-1}){
   int n=sign==1?d*(d-1)+1:d*(d-1)+2;
   z="";for(int j=0;j<d;j++)z+=sign==1?"3"+string(n-1,'0'):"48"+string(n-2,'0');
   checkseq(z,sign,d*n,false);
 }
}
