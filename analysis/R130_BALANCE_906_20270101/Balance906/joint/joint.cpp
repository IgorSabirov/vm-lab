#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <string>
#include <utility>
#ifdef NDEBUG
#error Enable assertions
#endif
using namespace std;
using Count = uint64_t;

// Digits above and below are stored in the high and low nibble of each byte.
struct State {
    int n = 0;
    array<uint8_t,24> x{};
    void push(int y) { assert(n < int(x.size())); x[n++] = y; }
    int g(int i) const { return x[i] >> 4; }
    int w(int i) const { return x[i] & 15; }
    int left(int i) const { return i ? i-1 : n-1; }
    int right(int i) const { return i+1 == n ? 0 : i+1; }
    bool eq(const State& b, int d = 0) const {
        if (n != b.n) return false;
        for (int i=0; i<n; ++i) if (x[i]!=b.x[(i+d)%n]) return false;
        return true;
    }
    string show() const {
        string g0,w0;
        for (int i=0; i<n; ++i) {
            g0+="0123456789ABCDEF"[g(i)];
            w0+="0123456789ABCDEF"[w(i)];
        }
        return g0 + "/" + w0;
    }
};
static int cat(int x) { return (x & 3)==3; }
struct Charge {
    int m=0,c=0,r=0,h=0,t=0;
    explicit Charge(const State& z) {
        for (int i=0;i<z.n;++i) {
            int x=z.w(i), a=x&1,b=x>>1&1,p=x>>2&1,q=x>>3;
            int y=z.w(z.right(i));
            m+=a+b; r+=p+q; h+=a*p+b*q;
            c+=a*(y>>1&1)*(b+(y&1));
            t+=(b-a)*(cat(z.w(z.left(i)))-cat(y));
        }
    }
    bool same(const Charge& b) const { return m==b.m && c==b.c && r==b.r && h==b.h; }
    int v() const { return c-r; }
};

static const auto rho=[] {
    array<array<int,16>,3> table{};
    for (auto& row:table) for (int x=0;x<16;++x) row[x]=x;
    for (auto a : {array<int,4>{2,1,9,6},array<int,4>{10,5,13,14}})
        for (int i=0;i<4;++i) {
            table[2][a[i]]=a[(i+1)%4];
            table[0][a[i]]=a[(i+3)%4];
        }
    return table;
}();
static State D(const State& z,int s) {
    State y=z;
    for (int i=0;i<z.n;++i) {
        int d=cat(z.w(z.left(i)))-cat(z.w(z.right(i)));
        y.x.at(i)=(z.x[i]&240)|rho[1+s*d][z.w(i)];
    }
    return y;
}
static State Q(const State& z,int s) {
    State y=z;
    for (int i=0;i<z.n;++i) {
        int dest = s>0 ? z.left(i) : z.right(i);
        y.x[dest]=(z.x[dest]&0xaa)|(z.x[i]&0x55);
    }
    return y;
}
static State L(State z,int s) {
    for (int i=0;i<z.n;++i) {
        int x=z.g(i), p=x&3, q=x>>2;
        bool meet=(p|q)==3;
        if (s>0) z.x[i]=(q<<4)|((p^(meet?q:0))<<6)|z.w(i);
        else     z.x[i]=(p<<6)|((q^(meet?p:0))<<4)|z.w(i);
    }
    return z;
}
struct Acts { int split=0,join=0; bool seam=false; };
static int merge(int a,int b) {
    if (a==0x10 && b==0x20) return 0x30;
    if (a==0x80 && b==0x40) return 0xc0;
    return 0;
}
static State I(const State& z,Acts& a) {
    State y;
    a.seam=merge(z.x[z.n-1],z.x[0])!=0;
    int i=int(a.seam);
    while (i<z.n) {
        int v=z.x[i], m=merge(v,z.x[z.right(i)]);
        if (m) {
            ++a.join; y.push(m); i+=2;
        } else {
            if (v==0x30 || v==0xc0) {
                ++a.split;
                y.push(v==0x30?0x10:0x80);
                y.push(v==0x30?0x20:0x40);
            } else y.push(v);
            ++i;
        }
    }
    assert(y.n==z.n+a.split-a.join);
    return y;
}
static State I(const State& z) { Acts a; return I(z,a); }
static State free_step(const State& z,int s) {
    return s==1 ? Q(D(z,1),1) : D(Q(z,-1),-1);
}
static State joint(const State& z,int s) {
    return s==1 ? L(Q(I(D(z,1)),1),1) : D(I(Q(L(z,-1),-1)),-1);
}
// Derived after the census. z is the lower word just before the first
// split with D moved before I, also in the inverse direction.
static bool predicts(const State& a, int s) {
    if (a.n!=3) return false;
    State z=s==1 ? a : D(a,-1);
    for (int i=0;i<3;++i) {
        if (z.x[i]!=0x30 && z.x[i]!=0xc0) continue;
        int u=z.w(z.right(i))&3, v=z.w(z.left(i))&3;
        if (s<0) swap(u,v);
        if ((u==1 && v==3) || (u==3 && v==2)) return true;
    }
    return false;
}

static void check(int n,int s) {
    Count total=1ull<<(8*n), changed=0, acts=0, balance=0, seams=0, index_lost=0;
    Count deltaCR=0,deltaOnChange=0,split=0,join=0;
    Count third=0, both=0;
    string seamExample="-",balanceExample="-",thirdExample="-",changeExample="-";
    array<Count,5> bins{};
    for (Count u=0;u<total;++u) {
        State x;
        for (int i=n-1;i>=0;--i) x.push((u>>(8*i))&255);
        State a=s==1 ? D(x,1) : Q(L(x,-1),-1);
        Acts act;
        State b=I(a,act);
        State y=s==1 ? L(Q(b,1),1) : D(b,-1);
        Charge qx(x),qa(a),qb(b),qy(y);
        assert(qa.same(qb) && qa.t==qb.t);
        assert(qx.m==qy.m && qx.h==qy.h && qx.v()==qy.v());
        assert(qa.v()-qx.v()==qa.t && qy.v()-qb.v()==-qb.t);
        assert(I(D(a,s)).eq(D(b,s)));
        assert(qy.same(Charge(free_step(x,s))));
        int delta=y.n-x.n;
        ++bins.at(delta+1);
        changed+=delta!=0; acts+=act.split+act.join>0;
        split+=act.split>0; join+=act.join>0;
        if (delta==0 && act.join+act.split) {
            ++balance;
            if (balanceExample=="-") balanceExample=x.show()+">"+a.show()+">"+b.show()+">"+y.show();
        }
        if (qx.c!=qy.c) {
            ++deltaCR;
            if (delta) {
                ++deltaOnChange;
                if (changeExample=="-") changeExample=x.show()+">"+y.show();
            }
        }
        State back=joint(y,-s);
        assert(back.eq(x,act.seam?1:0));
        seams+=act.seam;
        if (!back.eq(x)) {
            ++index_lost;
            if (seamExample=="-") seamExample=x.show()+">"+y.show()+">"+back.show();
        }
        if (act.join+act.split) {
            State yy=joint(y,s),ff=free_step(free_step(x,s),s);
            assert(Charge(yy).same(Charge(ff)));
            State yr=joint(yy,s),fr=free_step(ff,s);
            bool differs=!Charge(yr).same(Charge(fr));
            assert(differs==predicts(a,s));
            if (differs) {
                Charge joint3(yr),free3(fr);
                assert(joint3.c+1==free3.c && joint3.r+1==free3.r);
                int zeros=0;
                for (int k=0;k<n;++k) zeros+=x.w(k)==0;
                assert(zeros==int(s>0));
                ++third;
                if (thirdExample=="-") thirdExample=x.show()+">"+y.show()+">"+yy.show()+">"+yr.show()+"~"+fr.show().substr(n+1);
                State opposite=x, isolated=x;
                for (int j=0;j<3;++j) {
                    opposite=joint(opposite,-s);
                    isolated=free_step(isolated,-s);
                }
                if (!Charge(opposite).same(Charge(isolated))) ++both;
            }
        }
    }
    cout<<n<<','<<s<<','<<total<<','<<split<<','<<join<<','<<acts<<','<<balance<<','<<changed;
    for (Count k:bins) cout<<','<<k;
    cout<<','<<deltaCR<<','<<deltaOnChange<<','<<seams<<','<<index_lost<<','<<third<<','<<both<<','<<seamExample
        <<','<<balanceExample<<','<<changeExample<<','<<thirdExample<<endl;
}
int main() {
    cout<<"n,sign,starts,has_split,has_merge,active,balanced,changed,dm1,d0,dp1,dp2,dp3,"
        <<"dC_eq_dR_nonzero,also_length_change,seam,raw_back_mismatches,third_diff,both_directions_diff,seam_example,"
        <<"balanced_example,dC_example,third_step_vs_free"<<endl;
    for (int n=1;n<=3;++n) for (int s:{1,-1}) check(n,s);
}
