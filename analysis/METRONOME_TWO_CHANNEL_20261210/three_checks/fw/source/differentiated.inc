struct System { Dual m[6][6]{}, force[6]{}; };
System assembly(const DState& y,Dual r) {
    System a;
    Dual phi=y[2], w=y[8], sp=sin(phi), cp=cos(phi);
    const Dual ux[3]={cp,-.5*cp-.86602540378443865*sp,-.5*cp+.86602540378443865*sp};
    const Dual uy[3]={sp,-.5*sp+.86602540378443865*cp,-.5*sp-.86602540378443865*cp};
    a.m[0][0]=a.m[1][1]=total;
    a.m[2][2]=J+3*mass*r*r;
    for(int j=0;j<3;j++)
        a.force[j]=-(k*y[j]+c*y[6+j])*(j==2?rho2:1.);
    for(int i=0;i<3;i++) {
        int j=3+i;
        Dual ex=-uy[i],ey=ux[i], st=sin(y[j]),ct=cos(y[j]),v=y[j+6];
        Dual sx=mass*r*ux[i]+arm*st*ex, sy=mass*r*uy[i]+arm*st*ey;
        a.m[0][2]-=sy; a.m[1][2]+=sx; a.m[2][2]+=I*st*st;
        a.m[0][j]=arm*ct*ex; a.m[1][j]=arm*ct*ey; a.m[2][j]=arm*r*ct;
        a.m[j][j]=I;
        a.force[0]+=w*w*sx+2*w*arm*ct*v*ey+arm*st*v*v*ex;
        a.force[1]+=w*w*sy-2*w*arm*ct*v*ex+arm*st*v*v*ey;
        a.force[2]+=arm*r*st*v*v-2*I*st*ct*v*w;
        Dual sign=tanh(v/.05), z=sign*y[j];
        Dual gate=.5*(tanh((z+.192)/.05)-tanh((z-.273)/.05));
        a.force[j]=I*st*ct*w*w+arm*g*st-d*v+tau*sign*gate;
    }
    for(int i=0;i<6;i++) for(int j=i+1;j<6;j++) a.m[j][i]=a.m[i][j];
    return a;
}
// The last 3 coordinates have diagonal mass block. Remove constrained rows/columns
// at zero acceleration and eliminate all free pendula before solving the 3x3 block.
void solve(const System& a,int constrained,Dual out[6]) {
    Dual s[3][3],b[3];
    for(int i=0;i<3;i++){
        b[i]=a.force[i]; for(int j=0;j<3;j++) s[i][j]=a.m[i][j];
        for(int h=3;h<6;h++) if(!(constrained&(1<<h))) {
            Dual z=a.m[i][h]/I;
            b[i]-=z*a.force[h];
            for(int j=0;j<3;j++) s[i][j]-=z*a.m[h][j];
        }
    }
    for(int i=0;i<3;i++) if(constrained&(1<<i)) {
        for(int j=0;j<3;j++) s[j][i]=s[i][j]=0;
        s[i][i]=1.; b[i]=0.;
    }
    for(int i=1;i<3;i++) for(int j=0;j<i;j++){
        Dual z=s[i][j]/s[j][j];
        for(int h=j+1;h<3;h++) s[i][h]-=z*s[j][h];
        b[i]-=z*b[j];
    }
    for(int i=2;i>=0;i--){
        for(int j=i+1;j<3;j++) b[i]-=s[i][j]*out[j];
        out[i]=b[i]/s[i][i];
    }
    for(int h=3;h<6;h++) {
        Dual f=a.force[h];
        for(int i=0;i<3;i++) f-=a.m[h][i]*out[i];
        out[h]=(constrained&(1<<h))?0.:f/I;
    }
}
