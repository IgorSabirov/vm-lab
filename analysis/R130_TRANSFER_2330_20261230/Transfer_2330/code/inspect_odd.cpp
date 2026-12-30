#define main direct_main
#include "direct.cpp"
#undef main
int main() {
    Engine rule;
    for(bool inverse:{false,true})for(int m:{0,1,2,3,4,5,6,12}) {
        Ring ring={2,3,3,0};
        ring.resize(4+2*m);
        int t=0;
        for(int j=0;j<(inverse?3:4);j++){
            int endpoint=inverse?(41108+550*m+j*(12599+80*m)+840*j*(j-1)):(1+j*(102+14*m)+63*j*(j-1));
            while(t<endpoint){rule.advance(ring,inverse);++t;}
            string s=display(ring);
            size_t f=s.find_first_not_of('0');
            s=s.substr(f)+s.substr(0,f);
            cout<<inverse<<' '<<m<<' '<<j<<' '<<t<<' '<<ring.size()<<' ';
            for(size_t i=0;i<s.size();){
                cout<<s[i++]<<':';
                size_t k=i;
                while(i<s.size()&&s[i]=='0')i++;
                cout<<i-k<<' ';
            }
            cout<<'\n';
        }
    }
}
