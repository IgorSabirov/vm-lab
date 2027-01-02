// Distinct check of the short-ring wrapping terms in blocks.py.
// Uses the proved vacant-set reduction. Unlike the window method, this
// walks complete words of 4 * 6 bits, with multiplicities 3^(active ports).
#include <cstdio>
#include <cstdint>
#include <cassert>
static int mix(int p,int sign,int law) {
    int m=p&15;
    int a=(m%4)*4+m/4;
    if(law && (m&5) && (m&10)) a^= (m & (sign ? 3 : 12));
    return (p&48)|a;
}
static bool ispair(int a,int b) { return (a==1&&b==2)||(a==8&&b==4); }
int main() {
    long long sums[2][2]={},total=0;
    for(int seq=0;seq<(1<<24);seq++) {
        int x[5],y[9],w=1,k=0;
        for(int i=0;i<4;i++) {
            x[i]=(seq>>(6*i))&63;
            if(x[i]&16)w*=3;
            if(x[i]&32)w*=3;
        }
        total+=w;
        x[4]=x[0];
        for(int i=0;i<4;i++) {
            if(x[i]==3) {y[k++]=1;y[k++]=2;}
            else if(x[i]==12) {y[k++]=8;y[k++]=4;}
            else if(ispair(x[i],x[i+1])) {y[k++]=x[i]|x[i+1];}
            else if(!ispair(x[(i+3)&3],x[i])) {y[k++]=x[i];}
        }
        y[k]=y[0];
        for(int s=0;s<2;s++) for(int g=0;g<2;g++) {
            int z[9],d=0;
            for(int i=0;i<k;i++) {
                int a=y[i],b=y[i+1];
                if(s) z[i]=(mix(a,1,g)&21)|(mix(b,1,g)&42);
                else z[i]=mix((a&42)|(b&21),0,g);
            }
            z[k]=z[0];
            for(int i=0;i<k;i++) d+=(z[i]==3||z[i]==12)-ispair(z[i],z[i+1]);
            sums[s][g]+=d*w;
        }
    }
    assert(total==(1LL<<32));
    std::printf("n=4 full weighted input count %lld\n",total);
    for(int g=0;g<2;g++)for(int s=0;s<2;s++)std::printf("%c%c %lld\n",s?'-':'+',g?'G':'S',sums[s][g]);
    assert(sums[0][0]==192705412 && sums[1][0]==192705412);
    assert(sums[0][1]==133954432 && sums[1][1]==200506504);
}
