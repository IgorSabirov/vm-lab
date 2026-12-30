#include "model.h"
State parse(string w,int b){
  State z;z.n=w.size();int a=0;
  int j=0;for(auto c:w){
    int x=isdigit(c)?c-'0':10+c-'A',u=(x&1)+(x>>1&2),v=(x>>1&1)+(x>>2&2);
    z.x[j++]={u?u+4*(a++):0,v?v+4*((b++)%3):0};
  }return z;
}
int main(){
 ifstream in("out/ambig.csv");ofstream out("out/follow.csv");
 string line;getline(in,line);
 out<<"mode,u,a,v,b,plus,minus\n";
 while(getline(in,line)){
   replace(line.begin(),line.end(),',',' ');istringstream r(line);
   string mode,u,v;int a,b,c; r>>mode>>u>>a>>c>>v>>b>>c;if(mode=="DE")continue;
   out<<mode<<","<<u<<","<<a<<","<<v<<","<<b;
   for(int s:{1,-1}){
      auto x=parse(u,a),y=parse(v,b);int d=-1;
      for(int t=0;t<800;t++){
         auto p=x.step(s),q=y.step(s);
         if(((p.e^q.e)&4)||((p.y^q.y)&4)){d=t;break;}
      }
      out<<","<<d;
   }out<<"\n";
 }
}
