#define main initial_wave_solver
#include "waves/wave.cpp"
#undef main
extern "C" int pre(double *W, int length,double vs,double *xi,double *out) {
 double h=W[0],prev=W[1];X x{0,vs};int phase=0,tick=0;
 for(int n=1;n+1<length;n++){
    window=xi[tick];double wave=W[n+1];
    X y=move(x,phase,h,prev,wave);
    if(x.q<0&&y.q>=0){
        double l=0,r=1;
        for(int i=0;i<44;++i){
            double s=.5*(l+r);
            if(move(x,phase,s*h,prev,prev+s*(wave-prev)).q>0)r=s;else l=s;
        }
        double u=prev+l*(wave-prev);
        X z=move(x,phase,l*h,prev,u);
        out[2*tick]=h*(n-1+l);out[2*tick+1]=z.v;
        if(++tick==6)return 0;
        if(xi[tick]!=xi[tick-1]){window=xi[tick];y=move(z,phase,h*(1-l),u,wave);}
    }
    x=y;if(!phase && x.q<0)phase=1;
    if(phase==1 && x.q<=-.2)phase=2;
    prev=wave;
 }
 return 1;
}
