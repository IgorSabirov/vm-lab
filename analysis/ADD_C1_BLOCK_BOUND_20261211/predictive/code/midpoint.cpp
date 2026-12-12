// Independent stepper, equations using the board force balance.
// N=2,4,...,12 modified midpoint substeps. Extrapolate to zero h^2.
#include <array>
#include <cmath>
#include <algorithm>
using Real=long double;
using State=std::array<Real,16>;
static State velocity(const State& y){
    constexpr Real M=.12L+7*(.13L+.019L+.0086L), l=.0086L*.027L-.019L*.025L;
    constexpr Real J=.0086L*.027L*.027L+.019L*.025L*.025L,G=9.81L;
    State u{};
    std::copy(y.begin()+8,y.end(),u.begin());
    Real f=-M*(G*y[0]/.35L+.047L*y[8]),den=M;
    Real proj[8]{};
    for(int j=1;j<=7;j++){
        Real v=y[8+j],z=y[j],c=std::tanh(v/.05L);
        Real drive=.0000451L*c*(std::tanh((z*c+.192L)/.05L)-std::tanh((z*c-.273L)/.05L))/2;
        Real a=j==1 ? 1.L:(j<=4?1.006L:.994L);
        Real moment=l*G*std::sin(z)*a*a+drive-.0000024L*v;
        proj[j]=l*std::cos(z);
        f+=l*std::sin(z)*v*v-proj[j]*moment/J;
        den-=proj[j]*proj[j]/J;
        u[j+8]=moment;
    }
    u[8]=f/den;
    for(int j=1;j<=7;j++)u[8+j]=(u[8+j]-u[8]*proj[j])/J;
    return u;
}
static State extrapolate_step(const State& y,Real h){
    State table[6],v=velocity(y);
    for(int k=0;k<6;k++){
        int n=2*k+2;
        Real step=h/n;
        State a=y,b=y;
        for(int i=0;i<16;i++)b[i]+=step*v[i];
        for(int s=1;s<n;s++){
            State f=velocity(b);
            for(int i=0;i<16;i++)a[i]+=2*step*f[i];
            a.swap(b);
        }
        State f=velocity(b);
        for(int i=0;i<16;i++)table[k][i]=(a[i]+b[i]+step*f[i])/2;
        for(int j=k-1;j>=0;j--){
            Real w=Real((j+1)*(j+1))/((k+1)*(k+1)-(j+1)*(j+1));
            for(int i=0;i<16;i++)table[j][i]=table[j+1][i]+w*(table[j+1][i]-table[j][i]);
        }
    }
    return table[0];
}
extern "C" int check(const double *x,double *out){
    int bad=0;
    #pragma omp parallel for reduction(+:bad)
    for(int r=0;r<6;r++){
        State y{};
        for(int j=0;j<7;j++)y[9+j]=x[(r%2)*7+j];
        Real t=0,prev=0,limit=.002L/(1<<(r/2));
        int k=0;
        while(k<24 && t<30){
            Real h=limit;
            for(int j=9;j<=15;j++)h=std::min(h,.00001L+std::abs(y[j])/900.L);
            State z=extrapolate_step(y,h);
            if(y[1]<0 && z[1]>=0){
                Real dt=h*(-y[1])/(z[1]-y[1]);
                for(int m=0;m<4;m++){
                    State u=extrapolate_step(y,dt);
                    dt-=u[1]/u[9];
                }
                State u=extrapolate_step(y,dt);
                if(dt<0 || dt>h || u[9]<=0 || std::abs(u[1])>1.e-16L)bad++;
                out[48*r+2*k]=t+dt-prev;
                out[48*r+2*k+1]=u[9];
                prev=t+dt;k++;
            }
            y=z;t+=h;
        }
        if(k!=24)bad++;
    }
    return bad;
}
