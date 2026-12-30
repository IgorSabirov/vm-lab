#define main direct_main
#include "direct.cpp"
#undef main
#include <sstream>
int main(int argc, char** argv) {
    if (argc<3) return 2;
    Ring ring;
    for(char h:string(argv[1])) ring.push_back(string("0123456789ABCDEF").find(toupper(h)));
    Engine rule;
    ifstream in(argv[2]);
    int last=0;
    int index=0;
    string str;
    getline(in,str);
    bool inverse=string(argv[2]).find("reverse")!=string::npos;
    while(getline(in,str)) {
        int t=stoi(str.substr(0,str.find(',')));
        if ((inverse && index>=456 && (index-456)%126==0) || (!inverse && index>=1 && (index-1)%4==0)) {
            while(last<t) {rule.advance(ring,inverse);++last;}
            string s=display(ring);
            size_t f=s.find_first_not_of('0');
            s=s.substr(f)+s.substr(0,f);
            cout<<index<<' '<<t<<' '<<ring.size()<<' ';
            for(size_t i=0;i<s.size();){
                cout<<s[i++]<<':';
                size_t j=i;
                while(i<s.size()&&s[i]=='0')i++;
                cout<<i-j<<' ';
            }
            cout<<'\n';
        }
        if (++index>(inverse?456+126*7:32))break;
    }
}
