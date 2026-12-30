#include "../extension/model.h"
struct Key {
    unsigned char data[76];
    int idx;
    bool operator<(const Key& o)const{
       int d=memcmp(data,o.data,76);
       return d?d<0:idx<o.idx;
    }
};
vector<State> supports;
State initial(int id){
  auto a=supports[id/729];int c=id%729;
  for(int i=0;i<a.n;i++)for(auto z:{&a.x[i].a,&a.x[i].b}) if(*z){*z+=c%3;c/=3;}
  return a;
}
int main(){
 for(int n=3;n<=9;n++)
   for(int i=1;i<n;i++)for(int j=i+1;j<n;j++)for(int k=0;k<n;k++)for(int l=k+1;l<n;l++)for(int m=l+1;m<n;m++){
    State x{};x.n=n;x.x[0].a=1;x.x[i].a=5;x.x[j].a=9;x.x[k].b=1;x.x[l].b=5;x.x[m].b=9;
    supports.push_back(x);
   }
 int M=supports.size()*729;
 assert(M==3153654);
 vector<Key> keys(3*M);
 #pragma omp parallel for schedule(dynamic,1024)
 for(int i=0;i<M;i++){
    for(int b=0;b<3;b++)keys[3*i+b].idx=3*i+b;
    for(int s:{1,-1}){
      auto z=initial(i);
      for(int j=0;j<38;j++){
         int n=z.n;auto a=z.step(s);
         for(int b=0;b<3;b++){
             int e=(a.e>>(2-b))&1;
             int q=(a.relay>>1)&1;
             keys[3*i+b].data[2*j+(s<0)]=4*(3+s*(z.n-n))+2*((a.y>>2)&1)+(e^q);
         }
      }
    }
 }
 sort(keys.begin(),keys.end());
 ofstream out("counts.csv"),w("ties.csv");
 out<<"h,starts,classes,singletons,ambiguous,ambiguous_in_U\n";
 w<<"h,word,b,class_size\n";
 vector<int> per(M,-1);
 for(int h:{37,38}){
    int single=0,amb=0,classes=0;
    for(int i=0,j;i<3*M;i=j){
      j=i+1;
      while(j<3*M&&!memcmp(keys[i].data,keys[j].data,2*h))j++;
      classes++;if(j==i+1){single++;continue;}
      for(int k=i;k<j;k++){
        int id=keys[k].idx/3;
        if(per[id]<0){
          auto x=initial(id),y=x;per[id]=0;
          for(int t=1;t<=160;t++){y.step(1);if(y.same(x)){per[id]=t;break;}}
        }
        if(!per[id]){amb++;w<<h<<','<<initial(id).word()<<','<<keys[k].idx%3<<','<<j-i<<'\n';}
      }
    }
    out<<h<<','<<3*M<<','<<classes<<','<<single<<','<<3*M-single<<','<<amb<<endl;
    assert(h==37?amb>0:amb==0);
 }
}
