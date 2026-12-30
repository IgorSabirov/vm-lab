// Six coordinates, unlike the packed tags in model.h.  This checks every
// initial state, with no return-time or dynamical exclusions.
#include "coordinates.h"
using Trip = array<unsigned short,8*22>;
using Six = array<unsigned char,12>;
struct Row{Trip histogram{};Six recorded{},withsum{};};
void record(Row& row, State& a, int t, int dir){
   int n=a.len;
   if(dir<0)a.step(-1);
   int m[32]={},z=0,y=0;
   assert(a.len>=3&&a.len<32);
   for(int i=0;i<6;i++){
     int c=a.c[i],mask=(c==1?1:c==2?4:5);
     m[a.x[i]]+=mask*(i>=3?2:1);
   }
   for(int i=0;i<a.len;i++){
      int u=m[(i+a.len-1)%a.len], v=m[i], w=m[(i+1)%a.len];
      y+=((v&6)==6);z=(z+(u+1)*(v+1)*(w+1))%7;
      if(t<8){
         assert(a.len<=21);
         row.histogram[22*t+i]=1+u*256+v*16+w;
      }
   }
   if(t<8)sort(row.histogram.begin()+22*t,row.histogram.begin()+22*t+a.len);
   if(dir>0)a.step(1);
   int d=dir*(a.len-n);
   row.recorded[t]=((3+d)*2+(y>0))*7+z;
   row.withsum[t]=((3+d)*4+y)*7+z;
}
int main(){
  vector<State> states;
  // Quotient by rotations, no selection by colours or periods.
  for(int n=3;n<=9;n++)
  for(int u=1;u<n;u++)for(int v=u+1;v<n;v++)
  for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)for(int k=j+1;k<n;k++)
  for(int f=0;f<729;f++){
    State a{n,{0,u,v,i,j,k},{}};int q=f;
    for(int& x:a.c){x=q%3+1;q/=3;}
    string w=a.word();
    if(w>=w.substr(u)+w.substr(0,u)&&w>=w.substr(v)+w.substr(0,v))states.push_back(a);
  }
  int N=states.size();assert(N==1051254);
  vector<Row> rows(N);
  #pragma omp parallel for schedule(dynamic,256)
  for(int i=0;i<N;i++){
    auto a=states[i],b=a;
    for(int j=0;j<6;j++){
      record(rows[i],a,2*j,1);record(rows[i],b,2*j+1,-1);
    }
  }
  vector<int> order(N);
  cout<<"type,h,ambiguous,classes\n";
  auto run=[&](auto field,int unit,int bound,string name){
    for(int i=0;i<N;i++)order[i]=i;
    sort(order.begin(),order.end(),[&](int i,int j){return rows[i].*field<rows[j].*field;});
    for(int h=1;h<=bound;h++){
      int amb=0,num=0;
      for(int i=0,j;i<N;i=j){
        j=i+1;
        auto a=(rows[order[i]].*field).begin();
        while(j<N&&equal(a,a+unit*h,(rows[order[j]].*field).begin()))j++;
        if(j-i>1)amb+=j-i;
        num++;
      }
      cout<<name<<','<<h<<','<<amb<<','<<num<<endl;
      assert((h==bound)==(amb==0));
    }
  };
  run(&Row::recorded,2,6,"exists");run(&Row::withsum,2,6,"sum");run(&Row::histogram,44,4,"hist3");
}
