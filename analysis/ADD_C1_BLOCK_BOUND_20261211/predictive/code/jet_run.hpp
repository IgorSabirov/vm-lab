extern "C" int jets(const double *x,const double *dirs,double *out){
    int bad=0;
    #pragma omp parallel for reduction(+:bad) schedule(dynamic,1)
    for(int r=0;r<15;r++){
        State y{};
        for(int j=0;j<7;j++)y[9+j]=Jet(x[j],dirs[(r%5)*7+j]);
        ld t=0,mult=r/5==0 ? 1.L : (r/5==1?.7L:.5L);
        Jet prev=0;
        int k=0;
        while(k<24 && t<30){
            ld h=.002L;
            for(int j=9;j<=15;j++)h=std::min(h,.00001L+std::abs(y[j].a)/900.L);
            h*=mult;
            State z=extrapolate_step(y,h);
            if(y[1].a<0 && z[1].a>=0){
                Jet dt=h*(-y[1])/(z[1]-y[1]);
                for(int m=0;m<5;m++){
                    State u=extrapolate_step(y,dt);
                    dt-=u[1]/u[9];
                }
                State u=extrapolate_step(y,dt);
                Jet zz=u[1];
                if(dt.a<0 || dt.a>h || u[9].a<=0 || std::abs(zz.a)+std::abs(zz.b)+std::abs(zz.c)+std::abs(zz.d)>1.e-13L)bad++;
                Jet p=t+dt-prev,v=u[9];
                double *o=out+(r*24+k)*8;
                for(Jet e:{p,v}){*o++=e.a;*o++=e.b;*o++=e.c;*o++=e.d;}
                prev=t+dt;k++;
            }
            y=z;t+=h;
        }
        if(k!=24)bad++;
    }
    return bad;
}
