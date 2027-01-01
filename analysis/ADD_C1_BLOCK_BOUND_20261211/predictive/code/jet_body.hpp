using ld=long double;
struct Jet {
    ld a,b,c,d;
    constexpr Jet(ld a=0,ld b=0,ld c=0,ld d=0):a(a),b(b),c(c),d(d){}
    Jet& operator+=(Jet t){a+=t.a;b+=t.b;c+=t.c;d+=t.d;return *this;}
    Jet& operator-=(Jet t){a-=t.a;b-=t.b;c-=t.c;d-=t.d;return *this;}
};
inline Jet operator+(Jet x,Jet y){return x+=y;}
inline Jet operator-(Jet x,Jet y){return x-=y;}
inline Jet operator-(Jet x){return Jet()-x;}
inline Jet operator*(Jet x,Jet y){
 return {x.a*y.a,x.a*y.b+x.b*y.a,x.a*y.c+x.b*y.b+x.c*y.a,x.a*y.d+x.b*y.c+x.c*y.b+x.d*y.a};
}
inline Jet operator/(Jet x,Jet y){
 Jet z;z.a=x.a/y.a;z.b=(x.b-z.a*y.b)/y.a;z.c=(x.c-z.a*y.c-z.b*y.b)/y.a;z.d=(x.d-z.a*y.d-z.b*y.c-z.c*y.b)/y.a;return z;
}
inline Jet fun(Jet x,ld f,ld p,ld q,ld r){return {f,x.b*p,x.c*p+x.b*x.b*q/2,x.d*p+x.b*x.c*q+x.b*x.b*x.b*r/6};}
inline Jet cosine(Jet x){ld s=std::sin(x.a),c=std::cos(x.a);return fun(x,c,-s,-c,s);}
inline Jet sine(Jet x){ld s=std::sin(x.a),c=std::cos(x.a);return fun(x,s,c,-s,-c);}
inline Jet hyper(Jet x){ld t=std::tanh(x.a),p=(1-t)*(1+t);return fun(x,t,p,-2*t*p,(6*t*t-2)*p);}
using Real=Jet;
