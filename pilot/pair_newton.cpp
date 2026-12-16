// Pair elimination with monotone Newton on an attractive tridiagonal network.
// This fast path assumes a positive phase at each diagonal price. The
// independently checked lower bound is the final test of global accuracy.
#include "root.hpp"
#include <vector>
#include <algorithm>
#include <limits>
namespace {
template<bool monitor>
int pair_impl(int m,const double*a,const double*d,const double*b,
    const double*j,const double*e,double*h,double*t,double*value,int*sweeps,double target) {
    if(m<1) return -1;
    std::vector<double> diag(m),r(m);
    // h_i = B sqrt(d_i/a_i) majorizes the solution coordinatewise.
    double B2=1.;
    for(int i=0;i<m;i++) {
        if(!(a[i]>0 && d[i]>0 && b[i]>=0 && j[i]>0) ||
             (i+1<m && e[i]<0)) return -1;
        h[i]=std::sqrt(d[i]/a[i]);
    }
    for(int i=0;i<m;i++) {
        double off=(i ? e[i-1]*h[i-1] : 0)+(i+1<m ? e[i]*h[i+1]:0);
        B2=std::max(B2,(j[i]+off/h[i])/d[i]-1);
    }
    const double B=std::sqrt(B2);
    for(int i=0;i<m;i++) h[i]*=B;
    for(int it=0;it<50;it++) {
        double err=0.,cost=0.;
        for(int i=0;i<m;i++) {
            double p=h[i]*h[i], D=d[i]+3*a[i]*p;
            double v=t[i]=response(b[i],a[i],D);
            double u=v*v;
            double grad=d[i]+a[i]*(p+3*u);
            double curv=a[i]*(1-18*a[i]*u/(D+3*a[i]*u));
            double left=(i ? e[i-1]*h[i-1]:0);
            double right=(i+1<m ? e[i]*h[i+1]:0);
            r[i]=(grad-j[i])*h[i]-left-right;
            diag[i]=grad-j[i]+2*p*curv;
            err=std::max(err,std::abs(r[i]));
            cost+=.5*a[i]*(p*p+6*p*u+u*u)+d[i]*(p+u)-2*b[i]*v
                  -h[i]*(j[i]*h[i]+2*left);
        }
        *sweeps=it+1;
        *value=cost;
        if(!std::isfinite(cost)) return -3;
        // Includes the first sweep that recovers t at the initial h.
        if constexpr(monitor) if(cost<=target) return 0;
        if(err<1e-10) return 0;
        // Solve the tridiagonal Newton system by LDL^T elimination.
        for(int i=1;i<m;i++) {
            if(!(diag[i-1]>0)) return -2;
            double f=e[i-1]/diag[i-1];
            diag[i]-=f*e[i-1];
            r[i]+=f*r[i-1];
        }
        if(!(diag[m-1]>0)) return -2;
        r[m-1]/=diag[m-1];
        for(int i=m-2;i>=0;i--) r[i]=(r[i]+e[i]*r[i+1])/diag[i];
        for(int i=0;i<m;i++) {
            h[i]-=r[i];
            if(!(h[i]>0)) return -3;
        }
    }
    return -4;
}

} // namespace

extern "C" int pair_newton(int m,const double*a,const double*d,const double*b,
    const double*j,const double*e,double*h,double*t,double*value,int*sweeps) {
    return pair_impl<false>(m,a,d,b,j,e,h,t,value,sweeps,0.);
}

// Oracle stopping. F is computed during every sweep in both variants.
// Return status is unchanged. Check *value<=target separately.
extern "C" int pair_target(int m,const double*a,const double*d,const double*b,
    const double*j,const double*e,double*h,double*t,double*value,int*sweeps,double target) {
    return pair_impl<true>(m,a,d,b,j,e,h,t,value,sweeps,target);
}
