// Harmonic central springs, free z faces, periodic lateral coordinates.
#include <array>
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>
using V=std::array<double,3>;
struct BondDir {int x,y,z,a,b,sign;};
const BondDir dirs[]={{1,1,0,0,1,1},{1,-1,0,0,1,-1},{1,0,1,0,2,1},{-1,0,1,0,2,-1},{0,1,1,1,2,1},{0,-1,1,1,2,-1}};
struct Bond {int i,j;};
struct Sheet {
 int n,h,L,S; double mass; std::vector<V> u,v,f;
 std::vector<Bond> bonds[6]; std::array<std::vector<int>,2> face;
 Sheet(int n_,int h_,double m):n(n_),h(h_),L(n*n/2),S(L*h),mass(m),u(S),v(S),f(S){
  auto id=[&](int x,int y,int z){return ((z*n+(y+n)%n)*n/2+((x+n)%n)/2);};
  for(int b=0;b<6;b++){auto d=dirs[b];
   for(int z=0;z<h-d.z;z++)for(int y=0;y<n;y++)for(int x=(y+z)%2;x<n;x+=2)
    bonds[b].push_back({id(x,y,z),id(x+d.x,y+d.y,z+d.z)});
  }
  for(int k=1;k<L;k++)face[0].push_back(k); // no bath on the measured node, even in the pristine control
  for(int k=S-L;k<S;k++)face[1].push_back(k);
 }
 void force(){
  std::fill(f.begin(),f.end(),V{});
  for(int b=0;b<6;b++){
   auto d=dirs[b];
   for(auto bond:bonds[b]){int i=bond.i,j=bond.j;
    double s=.5*((u[j][d.a]-u[i][d.a])+d.sign*(u[j][d.b]-u[i][d.b]));
    f[i][d.a]+=s;f[j][d.a]-=s; f[i][d.b]+=d.sign*s;f[j][d.b]-=d.sign*s;
   }
  }
  for(auto& x:f[0]) x/=mass;
 }
 void kick(double t){for(int i=0;i<S;i++)for(int a=0;a<3;a++)v[i][a]+=t*f[i][a];}
 void drift(double t){for(int i=0;i<S;i++)for(int a=0;a<3;a++)u[i][a]+=t*v[i][a];}
 double current(int z){
  double j=0;
  for(int b=2;b<6;b++){auto d=dirs[b];for(int k=z*L;k<(z+1)*L;k++){auto bond=bonds[b][k];
    int i=bond.i,l=bond.j;double s=u[l][d.a]-u[i][d.a]+d.sign*(u[l][d.b]-u[i][d.b]);
    double vproj=v[i][d.a]+v[l][d.a]+d.sign*(v[i][d.b]+v[l][d.b]);
    j+=.25*s*vproj;
  }}return j/L; // positive from high z to low z
 }
 double bath(int side,bool fixed,double dt,double gamma,double temperature,double J,std::mt19937_64& gen,std::normal_distribution<double>& normal,std::vector<V>& noise){
  const auto& ids=face[side];double c=std::exp(-gamma*dt), vv=0,rr=0,vr=0;
  for(auto i:ids){for(int a=0;a<3;a++){double r=normal(gen);noise[i][a]=r;vv+=v[i][a]*v[i][a];rr+=r*r;vr+=v[i][a]*r;}}
  double av=c, ar=std::sqrt((1-c*c)*temperature);
  if(fixed){
   // Random reservoir mixing on the kinetic-energy sphere, with prescribed work.
   // No access to the defect, its frequency or phase. Both totals change by exactly +/- J*dt.
   double target=vv+(side?1:-1)*2*J*dt;
   if(target<=0)throw std::runtime_error("cold reservoir kinetic energy exhausted");
   ar=std::sqrt(target*(1-c*c)/(rr-vr*vr/vv));
   av=c*std::sqrt(target/vv)-ar*vr/vv;
  }
  for(auto i:ids)for(int a=0;a<3;a++)v[i][a]=av*v[i][a]+ar*noise[i][a];
  return .5*((av*av-1)*vv+ar*ar*rr+2*av*ar*vr);
 }
};
int main(int argc,char** argv){
 if(argc!=11) {std::cerr<<"N H m budget_mode dt t_end seed impulse gamma out\n";return 1;}
 int n=std::stoi(argv[1]),h=std::stoi(argv[2]);double m=std::stod(argv[3]),dt=std::stod(argv[5]),end=std::stod(argv[6]);
 std::string mode=argv[4];bool fixed=mode=="fixed";std::mt19937_64 gen(std::stoull(argv[7]));std::normal_distribution<double> normal;
 double I=std::stod(argv[8]),gamma=std::stod(argv[9]);Sheet s(n,h,m);std::vector<V> tmp(s.S);
 for(auto& v:s.v)for(double& a:v)a=std::sqrt(2.)*normal(gen);
 for(double& v:s.v[0])v/=std::sqrt(m);
 std::ofstream out(argv[10]);out<<std::setprecision(13)<<"t,vy,vx,u_y,J_quarter,J_mid,J_threequarter,Qcold,Qhot,Kcold_per_dof,Khot_per_dof\n";
 double qc=0,qh=0; const int nt=std::lround(end/dt), stride=std::max(1,int(std::lround(.25/dt)));
 for(int step=0;step<=nt;step++){
  if(step==std::lround(500/dt))s.v[0][1]+=I/m;
  if(step%stride==0){
   double T[2]={0,0}; for(int a=0;a<2;a++){for(int i:s.face[a])for(double v:s.v[i])T[a]+=v*v;T[a]/=(3*s.face[a].size());}
   out<<step*dt<<','<<s.v[0][1]<<','<<s.v[0][0]<<','<<s.u[0][1]<<','<<s.current(h/4-1)<<','<<s.current(h/2-1)<<','<<s.current(3*h/4-1)<<','<<qc<<','<<qh<<','<<T[0]<<','<<T[1]<<'\n';
  }
  if(step==nt)break;
  s.kick(dt/2);s.drift(dt/2);
  qc+=s.bath(0,fixed,dt,gamma,.75,.04*s.L,gen,normal,tmp);
  qh+=s.bath(1,fixed,dt,gamma,1.25,.04*s.L,gen,normal,tmp);
  s.drift(dt/2);s.force();s.kick(dt/2);
 }
}
