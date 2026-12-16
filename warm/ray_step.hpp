#pragma once
#include <algorithm>
#include <cmath>

// Quartic change along the forward ray:
//   P(t) = A t^4/4 + B t^3/3 + C t^2/2 + D t, A>0, D<0.
// Evaluate the endpoint and all positive real roots of P'. One real
// root uses the cancellation-resistant Cardano formula. In the case
// of three roots the cosine parametrization keeps all arithmetic real.
inline double ray_step(double A,double B,double C,double D) {
    if(!(A>0 && D<0)) return 0;
    const double m = -B/(3*A);
    const double p = C/(3*A)-m*m;
    const double q = m*m*m - (m*C+D)/(2*A);
    const double disc = q*q+p*p*p;
    double best=0, step=0;
    auto test=[&](double t) {
        // Newton refinement also recovers a tiny positive root lost to
        // subtraction when the other two roots have much larger scale.
        for(int i=0;i<2;++i) {
            double der=(3*A*t+2*B)*t+C;
            if(der==0) break;
            double proposed=t-(((A*t+B)*t+C)*t+D)/der;
            if(!(proposed>=0)) break;
            t=proposed;
        }
        if(!(t>0)) return;
        const double change=(((.25*A*t+B/3)*t+.5*C)*t+D)*t;
        if(change<best) { best=change; step=t; }
    };
    if(disc>0 || p>=0) {
        const double u=std::cbrt(q+std::copysign(std::sqrt(std::max(0.,disc)),q));
        test(m+(u==0 ? 0 : u-p/u));
    } else {
        const double r=std::sqrt(-p);
        const double angle=std::acos(std::clamp(q/(r*r*r),-1.,1.))/3;
        const double h=r*std::cos(angle), k=std::sqrt(3.)*r*std::sin(angle);
        test(m+2*h); test(m-h-k); test(m-h+k);
    }
    // Widely separated root scales can lose the smallest positive root
    // through subtraction. Check the derivative residual. If needed, use
    // bisection on the two increasing branches of the derivative cubic.
    auto derivative=[&](double t) { return ((A*t+B)*t+C)*t+D; };
    const double scale=((A*step+std::abs(B))*step+std::abs(C))*step-D;
    if(step==0 || std::abs(derivative(step))>1.e-10*scale) {
        auto bracket=[&](double lo,double hi) {
            for(int i=0;i<200;++i) {
                const double t=lo+(hi-lo)*.5;
                if(t==lo || t==hi) break;
                if(derivative(t)<0) lo=t;
                else hi=t;
            }
            test(hi);
        };
        double lo=0;
        const double extremum=B*B-3*A*C;
        if(B<0 && C>0 && extremum>0) {
            const double h=std::sqrt(extremum)-B;
            const double left=C/h, right=h/(3*A);
            if(derivative(left)>=0) bracket(0,left);
            lo=right;
        }
        if(derivative(lo)<0) {
            const double hi=2*std::max({std::abs(B/A),std::sqrt(std::abs(C/A)),
                                         std::cbrt(-D/A)});
            bracket(lo,hi);
        }
    }
    return step;
}

