// Initialization and a common sufficient global gap test included. Single-threaded C++17.
// Methods: DCA, exact-ray BDCA, AA(1) DCA, reduced Newton, full Newton,
// and site-block Jacobi Newton. All coordinates use h, t (mean, contrast).
#include <vector>
#include <cfenv>
#include <algorithm>
#include <chrono>
#include <limits>
#include "root.hpp"
#include "ray_step.hpp"
using Vec=std::vector<double>;
enum Method { DCA, BDCA, AA, PN, FULL, JAC };
namespace {
struct Problem {
    int m;
    const double *a,*d,*b,*j,*e;
    double *h,*t,*value;
    int *updates;

    inline double off(int i, const double* x) const {
        return (i ? e[i-1]*x[i-1] : 0.) + (i+1<m ? e[i]*x[i+1] : 0.);
    }
    inline double obj(const double *x,const double *y) const {
        double f=0.;
        for(int i=0;i<m;i++) {
            double p=x[i]*x[i], v=y[i]*y[i];
            f+=.5*a[i]*(p*p+6*p*v+v*v)+d[i]*(p+v)-2*b[i]*y[i]
                -j[i]*p-(i ? 2*e[i-1]*x[i]*x[i-1] : 0.);
        }
        return f;
    }
    // Warm scalar response uses the previous solution and a residual guard.
    // Avoid a generic cbrt initial guess in DCA on clustered problems.
    inline double warm(double s,double ai,double di,double x) const {
        for(int k=0;k<4;k++){
            double ax=ai*x*x;
            x+=(s-x*(di+ax))/(di+3*ax);
        }
        if(!(std::abs(s-x*(di+ai*x*x))<=1.e-13*(1+std::abs(s))))
            return response(s,ai,di);
        return x;
    }

    // A one-sided sufficient test for the validated coefficient range.
    // See the derivation in CHECK.md. Failure is inconclusive.
    inline bool ready(const double *H,const double *T) const {
        double sum=0.;
        for(int i=0;i<m;i++) {
            double x=H[i], y=T[i], low=x-std::abs(y);
            if(!(low>0 && x<=3 && a[i]*low*low>=1.103*d[i])) return false;
            double q=x*(d[i]+a[i]*(x*x+3*y*y)-j[i])-off(i,H);
            double s=y*(d[i]+a[i]*(y*y+3*x*x))-b[i];
            sum+=q*q+s*s;
        }
        return sum<=5.9e-7;
    }
    bool init() const {
        if (m>4096 || !std::numeric_limits<double>::is_iec559 ||
            std::fegetround()!=FE_TONEAREST) return false;
        for(int i=0;i<m;i++){
            double ai=a[i],di=d[i],bi=b[i],ji=j[i];
            if(!(ai>=.71 && ai<=1.39 && di>=.86 && di<=1.14 &&
               bi>0 && bi<=3 && bi*bi*ai<=4.001*di*di*di &&
               ji>=3.12495*di && ji<=4 &&
               (i+1==m || (e[i]>0 && e[i]<=.125))))return false;
            double row=ji+(i>0?e[i-1]:0.)+(i+1<m?e[i]:0.);
            if(!(row<=3.5499*di))return false;
            h[i]=std::sqrt(di/ai);
        }
        double b2=1.;
        for(int i=0;i<m;i++)
            b2=std::max(b2,(j[i]+off(i,h)/h[i])/d[i]-1);
        double B=std::sqrt(b2);
        for(int i=0;i<m;i++){
            h[i]*=B;
            t[i]=response(b[i],a[i],d[i]+3*a[i]*h[i]*h[i]);
        }
        return true;
    }
    template<Method method>
    int fixed() const {
        Vec Y(m),T(m),prevY,prevT,prevR;
        if constexpr(method==AA) { prevY.resize(m); prevT.resize(m); prevR.resize(m); }
        for(int k=1;k<=3000;k++) {
            double A=0.,B=0.,C=0.,q=0.,last=0.,num=0.,den=0.;
            for(int i=0;i<m;i++) {
                double field=j[i]*h[i]+off(i,h);
                double yp=warm(field+b[i],a[i],d[i],h[i]+t[i]);
                double ym=warm(field-b[i],a[i],d[i],h[i]-t[i]);
                Y[i]=(yp+ym)*.5;
                T[i]=(yp-ym)*.5;
                double dh=Y[i]-h[i];
                if constexpr(method==BDCA) {
                    double dt=T[i]-t[i];
                    double p=dh+dt,r=dh-dt;
                    double p2=p*p,r2=r*r;
                    A+=a[i]*(p2*p2+r2*r2);
                    B+=3*a[i]*(yp*p2*p+ym*r2*r);
                    C+=d[i]*(p2+r2)+3*a[i]*(yp*yp*p2+ym*ym*r2);
                    q+=j[i]*dh*dh+(i? 2*e[i-1]*last*dh:0.);
                    last=dh;
                }
                if constexpr(method==AA) {
                    double s=dh-prevR[i];
                    prevR[i]=dh;
                    num+=dh*s;
                    den+=s*s;
                }
            }
            if constexpr(method==AA) {
                // Scalar Anderson coefficient on the mean fixed-point map.
                // Extrapolate both means and contrasts, restart on increase.
                double step=(k>1 && den>0.) ? -num/den : 0.;
                for(int i=0;i<m;i++) {
                    h[i]=Y[i]+step*(Y[i]-prevY[i]);
                    t[i]=T[i]+step*(T[i]-prevT[i]);
                }
                double f=obj(h,t);
                if(!(f<=*value)) {
                    std::copy_n(Y.data(),m,h);
                    std::copy_n(T.data(),m,t);
                    f=obj(h,t);
                }
                *value=f;
                prevY.swap(Y); prevT.swap(T);
            } else {
                if constexpr(method==BDCA) {
                    double alpha=ray_step(A,B,C-2*q,-2*q);
                    for(int i=0;i<m;i++) {
                        h[i]=Y[i]+alpha*(Y[i]-h[i]);
                        t[i]=T[i]+alpha*(T[i]-t[i]);
                    }
                } else {
                    std::copy_n(Y.data(),m,h);
                    std::copy_n(T.data(),m,t);
                }
                *value=obj(h,t);
            }
            *updates=k;
            if(ready(h,t)) return 0;
            if(!std::isfinite(*value)) return -1;
        }
        return -2;
    }
    template<Method method>
    int sparse() const {
        Vec piv(m),rhs(m),D,G;
        if constexpr(method==FULL) {D.resize(m);G.resize(m);}
        for(int k=1;k<=50;k++) {
            // Assemble reduced residual and Jacobian, or the exact Schur
            // complement of the full Newton system after eliminating delta_t.
            for(int i=0;i<m;i++) {
                double x=h[i],y=t[i],xx=x*x,yy=y*y;
                double C=d[i]+3*a[i]*(xx+yy);
                double B=6*a[i]*x*y, ratio=B/C;
                double F=(d[i]+a[i]*(xx+3*yy)-j[i])*x-off(i,h);
                piv[i]=C-j[i]-B*ratio;
                rhs[i]=F;
                if constexpr(method==FULL) {
                    D[i]=ratio;
                    G[i]=((d[i]+a[i]*(yy+3*xx))*y-b[i])/C;
                    rhs[i]-=B*G[i];
                }
            }
            // One reciprocal per pivot and a backward substitution.
            for(int i=0;i<m;i++) {
                double z=i?e[i-1]*piv[i-1]:0.;
                double p=piv[i]-(i?e[i-1]*z:0.);
                if(!(p>0.)) return -3;
                piv[i]=1./p;
                rhs[i]=(rhs[i]+(i?e[i-1]*rhs[i-1]:0.))*piv[i];
            }
            for(int i=m-2;i>=0;i--)
                rhs[i]+=e[i]*piv[i]*rhs[i+1];
            for(int i=0;i<m;i++) {
                h[i]-=rhs[i];
                if constexpr(method==FULL) {
                    t[i]+=D[i]*rhs[i]-G[i];
                } else {
                    t[i]=warm(b[i],a[i],d[i]+3*a[i]*h[i]*h[i],t[i]);
                }
            }
            *updates=k;
            *value=obj(h,t);
            if(ready(h,t))return 0;
            if(!std::isfinite(*value))return -1;
        }
        return -2;
    }

    static inline void jac_step(int m,const double *__restrict a,const double *__restrict d,
            const double *__restrict b,const double *__restrict j,const double *__restrict e,
            const double *__restrict h,const double *__restrict t,
            double *__restrict next,double *__restrict contrast) {
        auto site=[&](int i, double off) {
            double x=h[i],y=t[i],xx=x*x,yy=y*y;
            double C=d[i]+3*a[i]*(xx+yy);
            double B=6*a[i]*x*y,A=C-j[i];
            double F=(d[i]+a[i]*(xx+3*yy)-j[i])*x-off;
            double G=(d[i]+a[i]*(yy+3*xx))*y-b[i];
            double r=1./(A*C-B*B);
            next[i]=x-(F*C-G*B)*r;
            contrast[i]=y-(G*A-F*B)*r;
        };
        site(0,m>1 ? e[0]*h[1] : 0.);
        for(int i=1;i<m-1;i++)
            site(i,e[i-1]*h[i-1]+e[i]*h[i+1]);
        if(m>1)site(m-1,e[m-2]*h[m-2]);
    }
    int jacobi() const {
        Vec H(m),T(m);
        double *x=h,*y=t,*X=H.data(),*Y=T.data();
        for(int k=1;k<=100;k++) {
            jac_step(m,a,d,b,j,e,x,y,X,Y);
            *value=obj(X,Y);
            *updates=k;
            if(ready(X,Y)) {
                if(X!=h) {
                    std::copy_n(X,m,h);
                    std::copy_n(Y,m,t);
                }
                return 0;
            }
            if(!std::isfinite(*value))return -1;
            std::swap(X,x);
            std::swap(Y,y);
        }
        return -2;
    }
    int run(int method) const {
        if(!init()) return -5;
        *updates=0;
        *value=obj(h,t);
        if(ready(h,t))return 0;
        switch(method) {
            case DCA: return fixed<DCA>();
            case BDCA: return fixed<BDCA>();
            case AA: return fixed<AA>();
            case PN: return sparse<PN>();
            case FULL: return sparse<FULL>();
            case JAC: return jacobi();
            default: return -4;
        }
    }
};
}
extern "C" int batch(int method,int repeat,int m,const double *a,const double *d,
         const double *b,const double *j,const double *e,
         double *h,double *t,double *val,int *updates,double *ms) {
    if(repeat<1 || m<1)return -4;
    Problem p{m,a,d,b,j,e,h,t,val,updates};
    auto tic=std::chrono::steady_clock::now();
    for(int r=0;r<repeat;r++) {
        int status=p.run(method);
        if(status!=0)return status;
    }
    auto toc=std::chrono::steady_clock::now();
    *ms=std::chrono::duration<double,std::milli>(toc-tic).count()/repeat;
    return 0;
}
