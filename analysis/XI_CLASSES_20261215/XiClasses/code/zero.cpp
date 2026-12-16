#define main base_main
#include "classes.cpp"
#undef main
int main(int argc,char**argv){
 if(argc!=2)return 2;
 ofstream f(string(argv[1])+"/zero.csv");f<<head<<"\n";
 W w{};w.fill(4);
 for(n=3;n<=12;n++){
  M=(1u<<n)-1;
  Runner r;Stat per[26]{};
  int id=0;for(int i=0;i<n;i++)id=id*3+1;
  r.process(w,1,id,f,per,nullptr);
  cout<<n<<" all-zero starts "<<per[2*n].run<<" masks "<<per[2*n].maxregs<<endl;
 }
 return 0;
}
