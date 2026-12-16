// Single-threaded C++17 DCA and boosted DCA for paired quartics.
// x+ = h+t and x- = h-t. The concave term is -h^T J h, with J
// symmetric tridiagonal, diagonal j and off-diagonal e. Assumptions:
// J positive semidefinite, a_i,d_i>0 and all inputs finite.
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>
#include "root.hpp"
#include "ray_step.hpp"

namespace {
template<bool boost, bool monitor=false>
int solve_pairs(int m,const double* a,const double* d,const double* b,
                const double* j,const double* e,const double* starts,int k,
                double* outh,double* outt,double* value,int* sweeps,double target=0.) {
    constexpr int limit=3000;
    constexpr double tol=1e-9;
    std::vector<double> h(m),t(m),yh(m),yt(m);
    double best=std::numeric_limits<double>::infinity();
    int failed=0;
    *sweeps=0;
    auto offer=[&](const double* H,const double* T,bool terminal=true) {
        double f=0;
        for(int i=0;i<m;++i) {
            const double h2=H[i]*H[i], t2=T[i]*T[i];
            f+=.5*a[i]*(h2*h2+6*h2*t2+t2*t2)+d[i]*(h2+t2)
               -2*b[i]*T[i]-j[i]*h2;
            if(i) f-=2*e[i-1]*H[i-1]*H[i];
        }
        // Avoid copying an intermediate solution that is not returned.
        if constexpr(monitor) if(!terminal && f>target) return;
        if(f<best) {
            best=f;
            std::copy_n(H,m,outh);
            std::copy_n(T,m,outt);
        }
    };
    for(int run=0;run<k;++run) {
        const double* start=starts+size_t(run)*2*m;
        std::copy_n(start,m,h.data());
        std::copy_n(start+m,m,t.data());
        offer(h.data(),t.data());
        if constexpr(monitor) if(best<=target) { *value=best; return failed; }
        for(int iter=0;iter<limit;++iter) {
            ++*sweeps;
            double A=0,B=0,C=0,coupling=0,previous=0;
            double norm=0,residual=0;
            for(int i=0;i<m;++i) {
                double field=j[i]*h[i];
                if(i) field+=e[i-1]*h[i-1];
                if(i+1<m) field+=e[i]*h[i+1];
                const double xp=response(field+b[i],a[i],d[i]);
                const double xm=response(field-b[i],a[i],d[i]);
                yh[i]=.5*(xp+xm);
                yt[i]=.5*(xp-xm);
                const double dh=yh[i]-h[i];
                norm=std::max(norm,std::abs(h[i]));
                residual=std::max(residual,std::abs(dh));
                if constexpr(boost) {
                    const double dt=yt[i]-t[i];
                    const double p=dh+dt,q=dh-dt;
                    const double p2=p*p,q2=q*q;
                    A+=a[i]*(p2*p2+q2*q2);
                    B+=3*a[i]*(xp*p2*p+xm*q2*q);
                    C+=d[i]*(p2+q2)+3*a[i]*(xp*xp*p2+xm*xm*q2);
                    coupling+=j[i]*dh*dh;
                    if(i) coupling+=2*e[i-1]*dh*previous;
                    previous=dh;
                }
            }
            const bool converged=residual<tol*(1+norm);
            if(converged || iter+1==limit) {
                // Both the tangent subproblem and the ray search are
                // monotone. The terminal DCA candidate is feasible.
                offer(yh.data(),yt.data());
                if constexpr(monitor) if(best<=target) { *value=best; return failed; }
                failed+=!converged;
                break;
            }
            if constexpr(boost) {
                // The exact derivative constant at y is -2 dh^T J dh.
                // The same coupling curvature enters the linear term.
                const double step=ray_step(A,B,C-2*coupling,-2*coupling);
                for(int i=0;i<m;++i) {
                    h[i]=yh[i]+step*(yh[i]-h[i]);
                    t[i]=yt[i]+step*(yt[i]-t[i]);
                }
            } else {
                h.swap(yh);
                t.swap(yt);
            }
            if constexpr(monitor) {
                offer(h.data(),t.data(),false);
                if(best<=target) { *value=best; return failed; }
            }
        }
    }
    *value=best;
    return failed;
}
} // namespace

// Starts are contiguous in (k,2,m) order. A sweep evaluates 2m scalar
// inverse derivatives. Return failed starts, or -1 on invalid dimensions.
extern "C" int graph_base(int method,int m,const double* a,const double* d,
    const double* b,const double* j,const double* e,const double* starts,
    int k,double* outh,double* outt,double* value,int* sweeps) {
    if(m<1 || k<1 || !a || !d || !b || !j || (m>1 && !e) || !starts ||
       !outh || !outt || !value || !sweeps) return -1;
    if(method==0) return solve_pairs<false>(m,a,d,b,j,e,starts,k,outh,outt,value,sweeps);
    if(method==1) return solve_pairs<true>(m,a,d,b,j,e,starts,k,outh,outt,value,sweeps);
    return -1;
}

// Optional oracle stopping for time-to-target comparisons. Check the
// supplied initial vector, then each accepted iterate after any boost.
// This bypasses remaining starts as soon as the global target is met.
// A zero status indicates a normal exit. Check *value<=target separately.
extern "C" int graph_target(int method,int m,const double* a,const double* d,
    const double* b,const double* j,const double* e,const double* starts,
    int k,double* outh,double* outt,double* value,int* sweeps,double target) {
    if(m<1 || k<1 || !a || !d || !b || !j || (m>1 && !e) || !starts ||
       !outh || !outt || !value || !sweeps) return -1;
    if(method==0) return solve_pairs<false,true>(m,a,d,b,j,e,starts,k,outh,outt,value,sweeps,target);
    if(method==1) return solve_pairs<true,true>(m,a,d,b,j,e,starts,k,outh,outt,value,sweeps,target);
    return -1;
}
