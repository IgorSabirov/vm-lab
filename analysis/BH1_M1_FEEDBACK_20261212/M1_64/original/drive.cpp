// Source, field and six-event preparation. The field is solved once per physical history.
// After the first down crossing the field equation in shot mode depends on the field alone.
#define main original_program
#include "meter.cpp"
#undef main
#include <stdexcept>
int main(int argc,char**argv){
 if(argc!=6)return 2;
 string path=argv[1];int N=atoi(argv[2]);double lam=atof(argv[3]),d=atof(argv[4]);bool replace_after=atoi(argv[5]);
 const double h=(phi(2)-phi(1.01))/N,T=4.04,L=.6;
 int j0=ceil(2.15/h), j1=j0+int(floor(.94648393046743869/(2*h)));
 vector<double>a(j1+1),b(j1+1),c(j1+1),w(j1+1),w0(j1+1);
 for(int j=1;j<j1;j++){
  double z=radius((j-j0)*h);
  double f=(z-1)*(z+1)*(1+2/(z*z));
  double v=f*(15./4+35./(4*z*z)+4.5/pow(z,4));
  w0[j]=exp(-.5*h*h*v);
  double y=(j0-N-j)*h;
  if(y>0 && y<L)v+=lam*pow(sin(M_PI*y/L),4);
  w[j]=exp(-.5*h*h*v);
 }
 ofstream ts(path+".events"),signal(path+".incident");
 ts<<setprecision(17);signal<<setprecision(17);
 X x{0,7.9119288929*(1+d)};int phase=0,tick=0;double prev=0;
 for(int n=0;n*h<=T;n++){
  int jmin=max(1,j0-n-1);
  for(int j=jmin;j<j1;j++)c[j]=w[j]*(b[j-1]+b[j+1])-a[j];
  double wave=(c[j0]-a[j0])/(2*h);
  if(n && tick<6){
   X y=move(x,phase,h,prev,wave);
   if(x.q<0&&y.q>=0){
    double l=0,r=1;
    for(int k=0;k<44;k++){
     double s=(l+r)/2;
     if(move(x,phase,h*s,prev,prev+s*(wave-prev)).q>0)r=s;else l=s;
    }
    double v=move(x,phase,h*l,prev,prev+l*(wave-prev)).v;
    ts<<++tick<<" "<<h*(n-1+l)<<" "<<v<<"\n";
    if(tick==6){
     if(phase!=2)throw runtime_error("receiver not on");
     signal<<h<<" "<<(n-1)<<"\n"<<prev<<"\n";
     // Save actual final two layers consistent with the wave recurrence at the previous node.
     ofstream st(path+".layers",ios::binary);
     st.write((char*)a.data(),a.size()*sizeof(double));st.write((char*)b.data(),b.size()*sizeof(double));
     if(replace_after)w.swap(w0);
    }
   }
   x=y;
   if(!phase && x.q<0)phase=1;
   if(phase==1&&x.q<=-.2)phase=2;
  }
  if(tick>=6)signal<<wave<<"\n";
  c[j0]+=h*force(x,phase,wave).source;
  prev=wave; a.swap(b);b.swap(c);
 }
 return tick==6?0:3;
}
