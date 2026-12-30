#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>
using namespace std;
const string H="0123456789ABCDEF", alphabet="679BDEF";
void I(const string &x,string &y){
 int n=x.size();y.clear();
 for(int i=0;i<n;i++){
   int s=x[i],b=x[i+1==n?0:i+1],p=x[i?i-1:n-1];
   if(s==3){y+=1;y+=2;}
   else if(s==12){y+=8;y+=4;}
   else if(s==1&&b==2)y+=3;
   else if(s==8&&b==4)y+=12;
   else if(!(p==1&&s==2)&&!(p==8&&s==4)) y+=x[i];
 }
}
int lut[32];
void QL(const string &x,string &y,int s){
 int n=x.size();y.resize(n);
 if(s==1)for(int i=0;i<n;i++)y[i]=lut[(x[i]&10)|(x[(i+1==n?0:i+1)]&5)];
 else for(int i=0;i<n;i++)y[i]=(lut[16+x[i]]&10)|(lut[16+x[(i?i-1:n-1)]]&5);
}
string known(const string &x,int d){
 if(x.size()!=4*d)return "";
 for(int j=0;j<4;j++){
   string result;
   for(int k=0;k<d;k++){
    int i=4*k+j;
    if(x[i]!=0||x[(i+1)%(4*d)]!=9||x[(i+3)%(4*d)]!=6||alphabet.find(H[x[(i+2)%(4*d)]])==string::npos)break;
    result+=H[x[(i+2)%(4*d)]];
   }
   if((int)result.size()==d)return result;
 }
 return "";
}
int main(){
 for(int s=0;s<16;s++){
  int v=(s>>2)|((s&3)<<2);if((s&5)&&(s&10))v^=s&12;
  lut[s]=v;lut[16+v]=s;
 }
 puts("d,sign,steps,orbits,exits,reentry");
 for(int d=1;d<=5;d++) {
 int steps=700,nn=1,orbits=0,exits[2]={0},back[2]={0};
 for(int j=0;j<d;j++)nn*=7;
 for(int ix=0;ix<nn;ix++){
   string initial,z;
   int a=ix;
   for(int j=0;j<d;j++){z+=alphabet[a%7];a/=7;}

   for(int j=0;j<d;j++)if(z.substr(j)+z.substr(0,j)<z)goto next;
   orbits++;
   for(char c:z){initial+=char(0);initial+=9;initial+=H.find(c);initial+=6;}
   for(int s:{1,-1}){
    string x=initial,y;
    bool out=false;
    for(int t=1;t<=steps;t++){
      if(s==1){I(x,y);QL(y,x,s);}else {QL(x,y,s);I(y,x);}
      if(!out){if(x.size()>4*d){out=true; exits[s==1]++;}else if(t>=3*d)break;continue;}
      auto result=known(x,d);
      if(!result.empty()){back[s==1]++;break;}
    }
   }
   next:;
 }
 for(int s:{1,-1})printf("%d,%d,%d,%d,%d,%d\n",d,s,steps,orbits,exits[s==1],back[s==1]);
 }
}
