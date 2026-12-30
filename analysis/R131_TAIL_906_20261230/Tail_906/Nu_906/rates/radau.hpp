// Included only in the calibration copy of Run. Radau IIA, 3 stages, order 5.
// Independent network algebra: species 8 is the absent photon (factor one).
bool radau_step(V &y,double x,double h,BG l,BG r,BG dl,BG dright,bool nuc){
 constexpr double rt=2.4494897427831780982;
 constexpr double C[3]={(4-rt)/10,(4+rt)/10,1.};
 constexpr double A[3][3]={
   {(88-7*rt)/360,(296-169*rt)/1800,(-2+3*rt)/225},
   {(296+169*rt)/1800,(88+7*rt)/360,(-2-3*rt)/225},
   {(16-rt)/36,(16+rt)/36,1./9}};
 constexpr int pair[13][4]={{0,8,1,8},{0,1,2,8},{2,1,4,8},{2,2,4,0},{2,2,3,1},
   {3,1,5,8},{3,2,5,0},{3,5,6,8},{4,0,3,1},{4,2,5,1},{4,5,7,8},{7,0,6,1},{6,1,5,5}};
 int nsp=nuc?8:2,dim=3*nsp,nr=nuc?13:1;
 double K[3][13][2]={},z[3][9];
 for(int j=0;j<3;++j){
    double c=C[j],u=1.-c;
    BG b=(u*u*(1+2*c))*l+(c*c*(1+2*u))*r+(h*c*u*u)*dl+(-h*c*c*u)*dright;
    const double X=x+h*c,T9=100.*exp(-X),T=T0*exp(-X),scale=h*rhs(X,b).t;
    int idx=0,ub=149;
    while(ub>idx+1){int m=(ub+idx)/2;if(weak[weakid][m][0]>T)ub=m;else idx=m;}
    auto W=weak[weakid];
    double weight=(T-W[idx][0])/(W[ub][0]-W[idx][0]);
    for(int b=0;b<2;b++)K[j][0][b]=weakmult*scale*((1-weight)*W[idx][1+b]+weight*W[ub][1+b]);
    if(nuc){
       int jj=clamp(int(lower_bound(rgrid,rgrid+ngrid,T9)-rgrid),1,ngrid-1);
       double g=(T9-rgrid[jj-1])/(rgrid[jj]-rgrid[jj-1]);
       double density=rho0*(w/.02242)*exp(3*(atend-b.a))/pow(4.5425e-8,3);
       for(int k=0;k<12;k++){
         auto P=pair[k+1];const double *v=forward_table+k*ngrid;
         double f=(1-g)*v[jj-1]+g*v[jj];
         double rev=f*abc[0][k]*pow(T9,abc[1][k])*exp(abc[2][k]/T9);
         K[j][k+1][0]=scale*f*density/(1+(P[0]==P[1]));
         K[j][k+1][1]=scale*rev*(P[3]==8?1.:density)/(1+(P[2]==P[3]));
         if(active && k==reaction)K[j][k+1][1]*=power;
       }
    }
    for(int a=0;a<nsp;a++)z[j][a]=y[a];
    z[j][8]=1.;
 }
 for(int iter=0;iter<15;iter++){
    double B[24][25]={};
    for(int i=0;i<dim;i++){
      B[i][i]=1;B[i][dim]=y[i%nsp]-z[i/nsp][i%nsp];
    }
    for(int j=0;j<3;j++){
       double f[8]={},J[8][8]={};
       for(int r=0;r<nr;r++){
          auto p=pair[r];
          double a=K[j][r][0],b=K[j][r][1];
          double q=a*z[j][p[0]]*z[j][p[1]]-b*z[j][p[2]]*z[j][p[3]];
          double grad[4]={a*z[j][p[1]],a*z[j][p[0]],-b*z[j][p[3]],-b*z[j][p[2]]};
          for(int v=0;v<4;v++)if(p[v]!=8){
             double s=v<2?-1.:1.;
             f[p[v]]+=s*q;
             for(int k=0;k<4;k++)if(p[k]!=8)J[p[v]][p[k]]+=s*grad[k];
          }
       }
       for(int i=0;i<3;i++)for(int k=0;k<nsp;k++){
          double *row=B[i*nsp+k];row[dim]+=A[i][j]*f[k];
          for(int e=0;e<nsp;e++)row[j*nsp+e]-=A[i][j]*J[k][e];
       }
    }
    for(int a=0;a<dim;a++){
       int pivot=a;
       for(int i=a+1;i<dim;i++)if(abs(B[i][a])>abs(B[pivot][a]))pivot=i;
       if(pivot!=a)for(int e=a;e<=dim;e++)swap(B[a][e],B[pivot][e]);
       for(int i=a+1;i<dim;i++){
          const double q=B[i][a]/B[a][a];
          if(q!=0.)for(int e=a+1;e<=dim;e++)B[i][e]-=q*B[a][e];
       }
    }
    double resid=0,step[24]={};
    for(int i=dim-1;i>=0;i--){
       double q=B[i][dim];
       for(int e=i+1;e<dim;e++)q-=B[i][e]*step[e];
       step[i]=q/B[i][i];double& a=z[i/nsp][i%nsp];a+=step[i];
       resid=max(resid,abs(step[i])/(abs(a)+1e-17));
    }
    if(resid<5e-12){
       for(int a=0;a<nsp;a++)y[a]=z[2][a];
       return true;
    }
 }
 return false;
}
