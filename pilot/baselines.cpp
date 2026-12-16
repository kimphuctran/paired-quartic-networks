// Single-threaded C++17 baselines for a separable positive quartic
// F(x) = sum_i(a_i x_i^4/4 + d_i x_i^2/2 - b_i x_i) - ||U^T x||^2/2.
// Each sweep calls the shared scalar response once for every row of U.
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <vector>
#include "root.hpp"
#include "ray_step.hpp"

namespace {
constexpr int iteration_limit = 3000;
constexpr double relative_tol = 1e-8;

template<size_t R> using Vec = std::array<double,R>;
template<size_t R> using Mat = std::array<Vec<R>,R>;
template<size_t R> inline double dot(const Vec<R>& p, const Vec<R>& q) {
    double s=0;
    for(size_t j=0;j<R;++j) s+=p[j]*q[j];
    return s;
}

template<size_t R> struct Problem {
    int n;
    const double *U,*a,*d,*b;
    int sweeps=0;
    double best=std::numeric_limits<double>::infinity();
    double* out;
    std::vector<double> x,y;
    Problem(int n_,const double* U_,const double* a_,const double* d_,
            const double* b_,double* out_) :
        n(n_),U(U_),a(a_),d(d_),b(b_),out(out_),x(n_),y(n_) {}

    // Evaluate the primal objective directly and preserve the best candidate.
    Vec<R> offer(const double* v) {
        Vec<R> z{};
        double f=0;
        for(int i=0;i<n;++i) {
            const double t=v[i];
            f+=((.25*a[i]*t*t+.5*d[i])*t-b[i])*t;
            for(size_t j=0;j<R;++j) z[j]+=U[i*R+j]*t;
        }
        f-=.5*dot(z,z);
        if(f<best) { best=f; std::copy_n(v,n,out); }
        return z;
    }
    inline double field(int i,const Vec<R>& z) const {
        double s=b[i];
        for(size_t j=0;j<R;++j) s+=U[i*R+j]*z[j];
        return s;
    }

    template<bool boost> bool dc(const double* initial) {
        Vec<R> z=offer(initial);
        if constexpr(boost) std::copy_n(initial,n,x.data());
        for(int iter=0;iter<iteration_limit;++iter) {
            Vec<R> t{};
            double A=0,B=0,C=0;
            ++sweeps;
            for(int i=0;i<n;++i) {
                const double v=y[i]=response(field(i,z),a[i],d[i]);
                for(size_t j=0;j<R;++j) t[j]+=U[i*R+j]*v;
                if constexpr(boost) {
                    const double h=v-x[i], hh=h*h;
                    A+=a[i]*hh*hh;
                    B+=3*a[i]*v*hh*h;
                    C+=(3*a[i]*v*v+d[i])*hh;
                }
            }
            Vec<R> delta;
            for(size_t j=0;j<R;++j) delta[j]=t[j]-z[j];
            const double e2=dot(delta,delta);
            const double tol=relative_tol*(1+std::sqrt(dot(z,z)));
            const bool converged=e2<=tol*tol;
            if(converged || iter+1==iteration_limit) {
                offer(y.data());
                return converged;
            }
            if constexpr(boost) {
                // For h=y-x, grad F(y)^T h = -||U^T h||^2.
                const double step=ray_step(A,B,C-e2,-e2);
                for(int i=0;i<n;++i) x[i]=y[i]+step*(y[i]-x[i]);
                // Reproject to prevent numerical drift after large steps.
                z.fill(0.);
                for(int i=0;i<n;++i)
                    for(size_t j=0;j<R;++j) z[j]+=U[i*R+j]*x[i];
            } else z=t;
        }
        return false;
    }

    struct Reduced {
        Vec<R> g;
        Mat<R> H;
        double f;
    };
    // Value, gradient and Hessian in one sweep. H is stored symmetrically.
    Reduced reduced(const Vec<R>& z,std::vector<double>& lift) {
        ++sweeps;
        Reduced s{};
        s.g=z; s.f=.5*dot(z,z);
        for(size_t j=0;j<R;++j) s.H[j][j]=1;
        for(int i=0;i<n;++i) {
            const double v=lift[i]=response(field(i,z),a[i],d[i]);
            const double v2=v*v, w=1/(d[i]+3*a[i]*v2);
            s.f-=(.75*a[i]*v2+.5*d[i])*v2;
            for(size_t j=0;j<R;++j) {
                const double u=U[i*R+j];
                s.g[j]-=u*v;
                for(size_t k=0;k<=j;++k) s.H[j][k]-=w*u*U[i*R+k];
            }
        }
        for(size_t j=0;j<R;++j) for(size_t k=0;k<j;++k) s.H[k][j]=s.H[j][k];
        return s;
    }

    // Cholesky solve in the positive definite region.
    bool direction(const Reduced& s, Vec<R>& p) const {
        Mat<R> L{};
        for(size_t i=0;i<R;++i) {
            for(size_t j=0;j<=i;++j) {
                double v=s.H[i][j];
                for(size_t l=0;l<j;++l) v-=L[i][l]*L[j][l];
                if(i==j) {
                    if(!(v>1e-11)) return false;
                    L[i][j]=std::sqrt(v);
                } else L[i][j]=v/L[j][j];
            }
            double v=-s.g[i];
            for(size_t j=0;j<i;++j) v-=L[i][j]*p[j];
            p[i]=v/L[i][i];
        }
        for(int i=int(R)-1;i>=0;--i) {
            double v=p[i];
            for(size_t j=i+1;j<R;++j) v-=L[j][i]*p[j];
            p[i]=v/L[i][i];
        }
        return true;
    }

    // Jacobi diagonalization is needed only if Cholesky breaks down.
    // Use a descent step with a component in the leftmost eigendirection.
    bool safeguard(const Reduced& s,Vec<R>& p) const {
        Mat<R> H=s.H, V{};
        for(size_t j=0;j<R;++j) V[j][j]=1;
        for(int sweep=0;sweep<12;++sweep) {
            bool changed=false;
            for(size_t i=0;i<R;++i) for(size_t j=i+1;j<R;++j) {
                if(std::abs(H[i][j])<1e-14) continue;
                changed=true;
                const double tau=(H[j][j]-H[i][i])/(2*H[i][j]);
                const double t=std::copysign(1.,tau)/(std::abs(tau)+std::hypot(1.,tau));
                const double c=1/std::sqrt(1+t*t), h=t*c;
                H[i][i]-=t*H[i][j]; H[j][j]+=t*H[i][j];
                H[i][j]=H[j][i]=0;
                for(size_t k=0;k<R;++k) {
                    if(k!=i && k!=j) {
                        const double u=H[k][i],v=H[k][j];
                        H[k][i]=H[i][k]=c*u-h*v;
                        H[k][j]=H[j][k]=h*u+c*v;
                    }
                    const double u=V[k][i],v=V[k][j];
                    V[k][i]=c*u-h*v; V[k][j]=h*u+c*v;
                }
            }
            if(!changed) break;
        }
        size_t col=0;
        for(size_t j=1;j<R;++j) if(H[j][j]<H[col][col]) col=j;
        const bool negative=H[col][col]<-1e-8;
        p.fill(0.);
        for(size_t j=0;j<R;++j) {
            double gj=0;
            for(size_t i=0;i<R;++i) gj+=s.g[i]*V[i][j];
            double step=-gj/std::max(.1,std::abs(H[j][j]));
            if(negative && j==col)
                step-=std::copysign(std::sqrt(-H[j][j]*n),gj);
            for(size_t i=0;i<R;++i) p[i]+=V[i][j]*step;
        }
        return negative;
    }

    bool newton(const double* initial) {
        Vec<R> z=offer(initial);
        Reduced s=reduced(z,x);
        const double cap=3*std::sqrt(double(n));
        for(int iter=0;iter<iteration_limit;++iter) {
            Vec<R> p{};
            bool neg=false;
            if(!direction(s,p)) neg=safeguard(s,p);
            const double tol=relative_tol*(1+std::sqrt(dot(z,z)));
            if(!neg && dot(s.g,s.g)<=tol*tol) {
                offer(x.data());
                return true;
            }
            const double slope=dot(p,s.g);
            const double length=std::sqrt(dot(p,p));
            double alpha=length>cap ? cap/length : 1.;
            bool accepted=false;
            for(int ls=0;ls<40;++ls,alpha*=.5) {
                Vec<R> trial;
                for(size_t j=0;j<R;++j) trial[j]=z[j]+alpha*p[j];
                const Reduced next=reduced(trial,y);
                const double slack=32*std::numeric_limits<double>::epsilon()*
                                   (1+std::abs(s.f));
                if(next.f<=s.f+1e-4*alpha*slope+slack) {
                    z=trial; s=next; x.swap(y); accepted=true;
                    break;
                }
            }
            if(!accepted) break;
        }
        offer(x.data());
        return false;
    }
};

template<size_t R> int run(int method,int n,const double* U,const double* a,
        const double* d,const double* b,const double* starts,int k,
        double* outx,double* value,int* sweeps) {
    Problem<R> p(n,U,a,d,b,outx);
    int failed=0;
    for(int j=0;j<k;++j) {
        const double* x=starts+size_t(j)*n;
        bool ok=method==0 ? p.template dc<false>(x) :
                method==1 ? p.template dc<true>(x) : p.newton(x);
        failed+=!ok;
    }
    *value=p.best;
    *sweeps=p.sweeps;
    return failed;
}
} // namespace

// Row-major arrays. Return the number of unsuccessful starts, or -1 on
// invalid input. Caller guarantees positive a,d and finite coefficients.
// Allocate output independently of the input buffers.
extern "C" int baseline(int method,int n,int r,const double* U,const double* a,
        const double* d,const double* b,const double* starts,int k,
        double* outx,double* value,int* sweeps) {
    if(n<1 || k<1 || method<0 || method>2 || !U || !a || !d || !b ||
       !starts || !outx || !value || !sweeps) return -1;
    switch(r) {
        case 1:return run<1>(method,n,U,a,d,b,starts,k,outx,value,sweeps);
        case 2:return run<2>(method,n,U,a,d,b,starts,k,outx,value,sweeps);
        case 3:return run<3>(method,n,U,a,d,b,starts,k,outx,value,sweeps);
        case 4:return run<4>(method,n,U,a,d,b,starts,k,outx,value,sweeps);
        default:return -1;
    }
}
