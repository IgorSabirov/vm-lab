#include "solver.cpp"
// Independently callable snapshot for Python's all-pair spot checks.
extern "C" void snapshot(int n,int*ix,double*r,double*state,double*ang,double*out){
 Vec stat(D);
 Model mod(G0,n,ix,r,stat.data(),1);mod.dt=.00125;
 Ang y{};
 for(int j=0;j<7;j++)y[j].q.a=ang[j];
 mod.forces(state,y,0);
 copy(mod.field.begin(),mod.field.end(),out);
}
