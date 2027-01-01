/* All starts of one, two or three cells modulo common rotation.
   Exact counts in both labelled and cyclic conventions, grouped by length histories. */
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <algorithm>
#include <unordered_map>
#include <vector>

using Key = std::uint64_t;
struct Ring { int n; unsigned char g[128], w[128]; };

int rho[3][16], paint[2][16];
void setup(){
    for (int x=0;x<16;x++) {
        rho[0][x]=rho[1][x]=rho[2][x]=x;
        int a=x&3,b=x>>2, e=(x&5)&&(x&10);
        paint[1][x]=b+4*(a^(e*b));
        paint[0][x]=4*a+(b^(e*a));
    }
    for (int c:{0,1}){
        int seq[]={2+8*c,1+4*c,9+4*c,6+8*c};
        for(int j=0;j<4;j++)for(int s:{-1,1})
            rho[1+s][seq[j]]=seq[(j+s+4)%4];
    }
}
inline void hit(Ring &z,int s){
    // Applying a power of rho never changes the catalyst bit.
    for(int i=0;i<z.n;i++){
        int l=(z.w[i?i-1:z.n-1]&3)==3;
        int r=(z.w[i+1==z.n?0:i+1]&3)==3;
        z.w[i]=rho[1+s*(l-r)][z.w[i]];
    }
}
inline void rewrite(const Ring& a,Ring& b){
    int n=a.n,j=0;
    for(int i=0;i<n;i++){
        int x=a.g[i], y=a.w[i], r=i+1==n?0:i+1, l=i?i-1:n-1;
        if(!y&&(x==3||x==12)){
            b.g[j]=x==3?1:8;b.w[j++]=0;
            b.g[j]=x==3?2:4;b.w[j++]=0;
        }else if(!y&&!a.w[r]&&((x==1&&a.g[r]==2)||(x==8&&a.g[r]==4))){
            b.g[j]=x==1?3:12;b.w[j++]=0;
        }else if(y||a.w[l]||!((x==2&&a.g[l]==1)||(x==4&&a.g[l]==8))){
            b.g[j]=x;b.w[j++]=y;
        }
    }
    assert(j>0&&j<=96);
    b.n=j;
}
inline void step(Ring& z,int s){
    Ring temp;
    if(s>0){
        hit(z,1);
        rewrite(z,temp);
        z.n=temp.n;
        for(int i=0;i<z.n;i++){
            int r=i+1==z.n?0:i+1;
            z.g[i]=paint[1][(temp.g[i]&10)|(temp.g[r]&5)];
            z.w[i]=(temp.w[i]&10)|(temp.w[r]&5);
        }
    }else{
        temp.n=z.n;
        for(int i=0;i<z.n;i++){
            int l=i?i-1:z.n-1;
            temp.g[i]=(paint[0][z.g[i]]&10)|(paint[0][z.g[l]]&5);
            temp.w[i]=(z.w[i]&10)|(z.w[l]&5);
        }
        rewrite(temp,z);
        hit(z,-1);
    }
}
struct Row{
    int indexed=0,cyclic=0,nonzero=0,cyclic_nonzero=0;
    int first=-1,first_nonzero=-1;
};
void show(int word,int n){
    if(word<0){printf("-,-");return;}
    unsigned g=0,w=0;
    for(int i=0;i<n;i++){
        g|=((word>>(8*i+4))&15)<<(4*i);
        w|=((word>>(8*i))&15)<<(4*i);
    }
    printf("%0*X,%0*X",n,g,n,w);
}
int main(){
    setup();
    puts("n,sign,n0,n1,n2,n3,n4,n5,indexed,cyclic,indexed_nonempty,cyclic_nonempty,g,w,g_nonempty,w_nonempty");
    for(int n=1;n<=3;n++){
        const int size=1<<(8*n);
        for(int s:{1,-1}){
            std::unordered_map<Key,Row> rows;
            int visited=0;
            for(int j=0;j<size;j++){
                int k=j,m=0;
                do {
                    k=((k&255)<<(8*n-8))|(k>>8);
                    ++m;
                }while(k>j);
                if(k<j)continue;
                visited+=m;
                Ring z;
                z.n=n;
                int has=0;
                for(int i=0;i<n;i++){
                    int q=j>>(8*(n-1-i));
                    z.g[i]=q>>4&15;
                    z.w[i]=q&15;
                    has|=z.w[i];
                }
                Key key=n;
                for(int t=1;t<=5;t++){
                    step(z,s);
                    key=key*128+z.n;
                }
                Row &a=rows[key];
                a.indexed+=m;
                a.cyclic++;
                if(a.first<0)a.first=j;
                if(has){
                    a.nonzero+=m;
                    a.cyclic_nonzero++;
                    if(a.first_nonzero<0)a.first_nonzero=j;
                }
            }
            assert(visited==size);
            std::vector<Key> keys;
            for(auto& it:rows)keys.push_back(it.first);
            std::sort(keys.begin(),keys.end());
            for(Key k:keys){
                const Row &a=rows[k];
                printf("%d,%d",n,s);
                for(int i=5;i>=0;i--)printf(",%d",int((k>>(7*i))&127));
                printf(",%d,%d,%d,%d,",a.indexed,a.cyclic,a.nonzero,a.cyclic_nonzero);
                show(a.first,n);putchar(',');show(a.first_nonzero,n);putchar('\n');
            }
        }
    }
}
