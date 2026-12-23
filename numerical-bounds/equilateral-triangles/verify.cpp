// Read the dyadic radii produced by make_input.py. All comparisons use integers.
// The approximate square-root guess is checked by exact integer squaring.
#include <cstdint>
#include <cstdlib>
#include <cstdio>
#include <cmath>
#include <vector>
#include <algorithm>
using namespace std;
using Z=__int128;
using I=int64_t;
using U=uint64_t;
constexpr I B=1LL<<46, P=221069929750888LL, A=44798133900177LL;
constexpr I S=100000000000LL, G=1LL<<14;
static void check(bool ok){if(!ok)abort();}

static I amp(U x){
    // floor(2^38 sqrt(A/x))
    Z z=(Z)A<<76;
    U h=U(sqrt((double)z/(double)x));
    check(h < (1ULL<<36));
    Z v=z/x;
    while((Z)h*h>v)--h;
    while((Z)(h+1)*(h+1)<=v)++h;
    check((Z)h*h<=v && (Z)(h+1)*(h+1)>v);
    return h;
}
static I jzero(U x){
    if(x<=12*B){
        // Fixed point scale 2^53. z approximates x_real^2/4.
        Z z=((Z)x*x)>>41;
        Z a=(Z)1<<53,total=a;
        for(int i=1;i<=38 && a;i++){
            a=((a*z)>>53)/(i*i);
            total+=(i&1)?-a:a;
        }
        return I(total/128);
    }
    // n = floor(2x/pi).  Reduced angle = x - pi/4 - n*pi/2.
    I n=I(2*(Z)x/P);
    I u=I((4*(Z)x-(2*n+1)*(Z)P)/4);
    check(-B<=u && u<=B);
    I z=I((Z)u*u/B), c=B, s=u, e=B, o=u;
    for(int i=2;i<=18;i+=2){
        e=I((Z)e*z/B)/(i*(i-1));
        o=I((Z)o*z/B)/(i*(i+1));
        if((i/2)&1){c-=e;s-=o;}else{c+=e;s+=o;}
    }
    if(n&1){I tmp=c;c=-s;s=tmp;}
    if(n&2){c=-c;s=-s;}
    I h=B,p=B,q=0;
    for(int j=1;j<20 && h;j++){
        h=I((Z)h*B*(2*j-1)*(2*j-1)/(8*(Z)j*x));
        ((j&1)?q:p)+=(j&2)?-h:h;
    }
    I phase=I(((Z)c*p+(Z)s*q)/B);
    return I((Z)amp(x)*phase/(1LL<<38));
}
struct Row{I r,w;};
vector<Row> rows;
I tests=0;
double slack=1,where=0;
static Z value(I t){
    Z y=0;
    for(auto rw:rows){
        U x=U((Z)t*rw.r/G);
        y+=Z(rw.w)*(jzero(x)-B);
    }
    ++tests;
    double display=double(y)/(double(B)*S);
    if(display<slack){slack=display;where=double(t)/G;}
    // Deduct 3 x 10^-8 for the Bessel enclosures.
    return y-Z(3)*1000*B;
}
static bool prove(I l,I r,Z yl,Z yr){
    Z f=min(yl,yr);
    // M = 10 / h where h^2 <= t, h >= 1; the global M=10 works below 1.
    I h=1;
    while(4*h*h*G<=l)h*=2;
    if(f>0 && f<=Z(10)*S*B && f*8*G*G*h > Z(10)*S*B*(r-l)*(r-l))return true;
    if(f<=0||r-l<2){
        printf("Failed near %.8f..%.8f; min %.15g at %.8f\n",double(l)/G,double(r)/G,slack,where);
        return false;
    }
    I m=(l+r)/2;
    Z ym=value(m);
    return prove(l,m,yl,ym) && prove(m,r,ym,yr);
}
int main(){
    int n;check(scanf("%d",&n)==1&&n<600&&n>0);
    I s=0;
    for(int i=0;i<n;++i){
        long long r,w;check(scanf("%lld%lld",&r,&w)==2);
        check(r>0&&r<4*B&&-3*S<=w&&w<=3*S);
        s+=llabs(w);rows.push_back({r,w});
    }
    check(s<=3*S);
    I l=G/8;Z yl=value(l);
    while(l<65536*G){
        I r=min<I>(l+4*G,65536*G);
        Z yr=value(r);
        if(!prove(l,r,yl,yr))return 1;
        l=r;yl=yr;
    }
    printf("Verified %d radii with %lld evaluations. Smallest sampled difference %.14g at t=%.8f.\n",n,(long long)tests,slack,where);
}

