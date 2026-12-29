// Independent of sparse coordinates. Verify each claimed primitive return on bare masks.
#define NO_MAIN
#include "../split_release/factorial/compare.cpp"
int main(int argc,char **argv){
 table();
 ifstream f(argv[1]);string line;getline(f,line);
 int ng=0,ns=0;
 while(getline(f,line)){
    replace(line.begin(),line.end(),',',' ');istringstream is(line);
    string word,law;int h;is>>word>>law>>h;
    assert(h>0);(law=="G"?ng:ns)++;
    for(int b=0;b<2;b++){
       unsigned char a[CAP],e[CAP];int n=word.size();
       for(int j=0;j<n;j++)a[j]=word[j]-'0';
       auto in=a,out=e;
       for(int t=1;t<=h;t++){
          assert(n+10<CAP);
          n=bare(in,out,raw[b][law=="G"?5:4],n,b);swap(in,out);
          bool ret=false;
          if(n==int(word.size()))for(int j=0;j<n;j++){
            bool match=true;
            for(int i=0;i<n;i++)if(in[(j+i)%n]!=word[i]-'0'){match=false;break;}
            if(match)ret=true;
          }
          assert(ret==(t==h));
       }
    }
 }
 cout<<"First returns, both directions, unlabelled masks: "<<ng<<" G and "<<ns<<" S."<<endl;
}
