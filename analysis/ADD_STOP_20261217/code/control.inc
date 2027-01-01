int main(int argc,char**argv){
 assert(argc==2);string folder=argv[1];
 ifstream file(folder+"/cases");
 string name,w,big;char law;int t0,det;
 while(file>>name>>law>>w>>t0>>det)if(name=="big")big=w;
 assert(big.size()==1024);
 cout<<"ray,omit_at,branch,t,n,S1,M1,S2,M2,C1,C2,restored_after_trial\n";
 int num=0;
 for(int sign:{1,-1})for(int at:{100,128,192,256}){
   Ring orig("big",'X',big,sign,at,0);
   if(sign<0)orig.contact();
   for(int t=0;t<at;t++){orig.contact();orig.flow(false);}
   for(int action=0;action<3;action++){
     Ring z=orig;ostringstream os;
     for(int t=at;t<=at+256;t++){
       int n=z.x.size(),s=0,m=0,p=0,q=0,h=0,l=0,r=0,j=0;
       for(int u=0;u<n;u++){
         int a=z.x[u].code,b=z.x[(u+1)%n].code;
         s+=a==3;p+=a==12;m+=a==1&&b==2;q+=a==8&&b==4;
         h+=(a&5)==1;l+=(a&10)==2;r+=(a&5)==4;j+=(a&10)==8;
       }
       assert(h*l==64464&&r*j==68117);
       string mode=action==0?"normal":action==1?"skipI":"wait";
       os<<sign<<','<<at<<','<<mode<<','<<t<<','<<n<<','<<s<<','<<m<<','<<p<<','<<q<<','<<h*l<<','<<r*j<<",1\n";
       if(t==at+256)break;
       if(t!=at||action==0)z.contact();
       if(t!=at||action!=2)z.flow(false);
     }
     for(int t=at+255;t>=0;t--){
        if(t!=at||action!=2)z.flow(true);
        if(t!=at||action==0)z.contact();
     }
     if(sign<0)z.contact();
     assert(z.restored());num++;cout<<os.str();
   }
 }
 cerr<<"named roundtrip trials="<<num<<" OK\n";
}
