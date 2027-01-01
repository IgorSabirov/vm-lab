// Only omissions of a split that is present at the chosen step. At the undo
// cut it is still a single cell, and carries the same passive label.
int main(int argc,char**argv){
 assert(argc==2); string folder=argv[1];
 ifstream file(folder+"/cases");
 string name,w,big;char law;int t0,det;
 while(file>>name>>law>>w>>t0>>det)if(name=="big")big=w;
 assert(big.size()==1024);
 cout<<"ray,t,site,context,skipped_tag,predicted,tag_b,tag_a,at_one,at_two,seen_b,seen_a,restored\n";
 int trials=0,yes=0;
 for(int sign:{1,-1}){
   int at=100;
   Ring main("big",'X',big,sign,at,0);
   if(sign<0)main.contact();
   for(int t=0;t<at;t++){main.contact();main.flow(false);}
   int n=main.x.size();
   auto sym=[&](int j){int v=main.x[(j+n)%n].code;
     return sign==1?v:(v&1)*8+(v&2)*2+(v&4)/2+(v&8)/8;};
   for(int j=0;j<n;j++)if(sym(j)==12){
      Ring z=main;
      int ib=sign==1?1:2,ia=sign==1?0:3;
      int pred=sym(j-1)==2&&sym(j+1)==1;
      int b=pred?z.x[(j+n-1)%n].t[ib]%K:0,a=pred?z.x[(j+1)%n].t[ia]%K:0;
      int id=z.x[j].t[sign==1?3:0]%K;assert(id);
      z.skip=id;z.contact();z.skip=0;z.flow(false);
      int sb=0,sa=0;
      auto evaluate=[&](){
        int eff=0;
        for(int h=0;h<(int)z.x.size();h++){
           Cell &p=z.x[h];int code=sign==1?3:12;
           if(p.code==code){eff++;sb=p.t[ib]%K;sa=p.t[ia]%K;}
           assert(z.merge(p.code,z.x[(h+1)%z.x.size()].code)!=code);
        }return eff;
      };
      int one=evaluate();assert(one==0);
      z.contact();z.flow(false);
      int two=evaluate();
      assert(two==pred&&sb==b&&sa==a);
      z.flow(true);z.contact();z.flow(true);z.skip=id;z.contact();z.skip=0;
      for(int t=at;t>0;t--){z.flow(true);z.contact();}
      if(sign<0)z.contact();
      assert(z.restored());trials++;yes+=pred;
      cout<<sign<<','<<at<<','<<j<<','<<hex<<sym(j-1)<<"c"<<sym(j+1)<<dec<<','<<id<<','<<pred<<','<<b<<','<<a<<','<<one<<','<<two<<','<<sb<<','<<sa<<",1\n";
   }
 }
 cerr<<"named single-site tests="<<trials<<" reactivations="<<yes<<" OK\n";
}
