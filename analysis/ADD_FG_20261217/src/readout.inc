// Inside Ring. Pure observers; no condition in step I or transport uses them.
 void observe(int t) {
   int n=x.size(), m=word.size();
   vector<int> H(m),B(m); // left and right atoms
   long long Z=0;
   int split1=0,split2=0,merge1=0,merge2=0,active=0;
   for(int i=0;i<n;i++){
     const Cell &cell=x[i]; const Node& name=nm.v[cell.name];
     H[name.L]++;B[name.R]++;
     int h=__builtin_popcount(cell.code);
     Z+=h*h;
     active+=h;
     split1+=cell.code==3;
     split2+=cell.code==12;
     if(cell.code==1 || cell.code==8){
       int other=x[(i+1)%n].code;
       merge1+=(cell.code==1&&other==2);
       merge2+=(cell.code==8&&other==4);
     }
   }
   long long sh=0,sb=0;int h0=0,b0=0;
   for(int i=0;i<m;i++){sh+=1LL*H[i]*H[i];sb+=1LL*B[i]*B[i];h0+=!H[i];b0+=!B[i];}
   assert(active==labels && sh*m>=1LL*n*n && sb*m>=1LL*n*n);
   heights<<id<<','<<sign<<','<<t<<','<<n<<','<<sh<<','<<sb<<','<<h0<<','<<b0<<','<<Z<<','<<split1<<','<<merge1<<','<<split2<<','<<merge2<<'\n';
   if(detail && (t==0 || t==T || ((t&(t-1))==0 && t>=32))){
     profiles<<id<<','<<sign<<','<<t;
     for(int h:H)profiles<<','<<h;
     profiles<<";"; for(int h:B)profiles<<','<<h;
     profiles<<'\n';
   }
   // Oriented contacts with separating transport. B/C at a swap are controls.
   bool lane2=lanes==2&&!plus;
   if(!(lane2?split2:split1) || (!plus && lanes==1 && !js))return;
   int a=lane2?3:0,b=lane2?2:1;
   int ma=1<<a,mb=1<<b;
   tokens<<id<<','<<sign<<','<<t<<','<<n<<','<<(lane2?2:1)<<',';
   for(const Cell& cell:x)if(cell.code==ma+mb)tokens<<cell.t[a]%K<<' ';
   tokens<<',';
   for(const Cell& cell:x){
     if((cell.code&(mb|(1<<(b^2))))==mb)tokens<<-(cell.t[b]%K)<<' ';
     if((cell.code&(ma|(1<<(a^2))))==ma)tokens<<cell.t[a]%K<<' ';
   }
   tokens<<',';
   for(int i=0;i<n;i++){
     int code=x[i].code;
     if((code&(mb|(1<<(b^2))))==mb)tokens<<i<<' ';
     if((code&(ma|(1<<(a^2))))==ma)tokens<<i<<' ';
   }
   tokens<<'\n';
 }
