// Fast sufficient gap test. See the accompanying note for the assumptions
// and numerical safety margins. Failing the test does not disprove optimality.
// The independent exact checker needs neither these margins nor this window.
#include <cmath>
#include <limits>
#include <cfenv>
extern "C" int fast_check(int m,const double*a,const double*d,const double*b,
     const double*j,const double*e,const double*h,const double*t) {
    if(m<1 || m>1000000 || !std::numeric_limits<double>::is_iec559 ||
       std::fegetround()!=FE_TONEAREST) return 0;
    for(int i=0;i<m;i++) {
        const double A=a[i],D=d[i],B=b[i],J=j[i],H=h[i],T=t[i];
        if(!(A>=.71 && A<=1.39 && D>=.86 && D<=1.14 &&
             B>=0 && B<=3 && J>=0 && J<=4 && H>=1.01 && H<=2.4 &&
             T>=0 && T<=1 && (i+1==m || (e[i]>=0 && e[i]<=.125)))) return 0;
        if(!(A*H*H>D+.00001 && J>=3.12495*D && B*B*A<=4.001*D*D*D))return 0;
        const double l=i ? e[i-1]*h[i-1]:0;
        const double r=i+1<m ? e[i]*h[i+1]:0;
        const double q=H*(D+A*(H*H+3*T*T)-J)-l-r;
        const double s=T*(D+A*(T*T+3*H*H))-B;
        if(!(std::abs(q)<=1.e-8 && std::abs(s)<=1.e-8)) return 0;
    }
    return 1; // E(h,t) - E* <= 4e-13 m under the stated assumptions.
}
