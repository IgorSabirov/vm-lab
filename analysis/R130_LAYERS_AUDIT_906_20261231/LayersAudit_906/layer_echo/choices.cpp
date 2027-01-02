// Requires unmodified feedback/feedback.cpp of the base PR.
#define main archived_main
#include "feedback.cpp"
#undef main
int main(int argc,char**argv){
  assert(argc==2);prepare();
  ifstream f(argv[1]);string l;getline(f,l);
  set<pair<int,W>>seen;
  cout<<"id,s,rank,plan,difference\n";
  int row=0; long checks[2]={},survive[2]={},periodic[2]={},g72[2]={},valid_max_gap[2]={},max_failure[2]={};
  while(getline(f,l)){
    row++;istringstream inp(l);string a[12];for(auto&j:a)getline(inp,j,',');
    for(int s:{-1,1}){
      W x=dec(a[6]),y=dec(a[7]);
      if(s>0){turn(x,1);turn(y,1);}
      auto X=orbit(x,s),Y=orbit(y,s);
      assert(X.tape.e==Y.tape.e);
      int h=0;while(h<P&&X.tape.d[h]==Y.tape.d[h])h++;assert(h<P);
      int u=(h+1)%P;
      if(!seen.insert({s,canon(Y.state[u])}).second)continue;
      int rank=0;
      string base(1,'4'+Y.tape.d[h]-X.tape.d[h]);
      W current=canon(Y.state[u]);
      for(int t=1;t<=P;t++){
        W pre=current;auto r=arc(pre,s);pre=canon(pre);
        W out=pre;vector<Patch> one;turn(out,s,&one);current=out;
        base+=char('4'+r.d-X.tape.d[(u+t-1)%P]);
        for(Patch p:one){
          W v=out;apply(v,p); W initial=v; int d=s>0;checks[d]++;
          string deltas=base;
          for(int g=1;g<=P;g++){
            auto q=arc(v,s);
            if(q.e!=X.tape.e[(u+t+g-1)%P]){max_failure[d]=max(max_failure[d],long(g));break;}
            deltas+=char('4'+q.d-X.tape.d[(u+t+g-1)%P]);
            W second=canon(v);
            W post=second;vector<Patch>two;turn(post,s,&two);
            for(Patch b:two){
              W z=post;apply(z,b);
              if(!rot(z,X.state[(u+t+g)%P]))continue;
              if(g==P)g72[d]++; valid_max_gap[d]=max(valid_max_gap[d],long(g)); cout<<row<<","<<s<<","<<++rank<<","<<t<<":"<<p.at<<":"<<(p.mask==5?"A":"B")<<":"<<g<<":"<<b.at<<":"<<(b.mask==5?"A":"B")<<","<<deltas<<"\n";
            }
            turn(v,s); if(g==P){survive[d]++;periodic[d]+=rot(initial,v);}
          }
        }
      }
      if(rank!=4)cerr<<"extra "<<rank<<endl;
    }
  }
  assert(row==9972&&seen.size()==5016); for(int d:{0,1})cerr<<(2*d-1)<<","<<checks[d]<<","<<survive[d]<<","<<periodic[d]<<","<<g72[d]<<","<<valid_max_gap[d]<<","<<max_failure[d]<<endl;
}
