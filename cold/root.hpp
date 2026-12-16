#pragma once
#include <cmath>
// Exact inverse of a*x^3 + d*x = s, evaluated in binary64.
// Start with the smaller of the linear and cubic upper bounds.
// Four Newton steps from this start give a close initial value; one extra
// correction minimizes rounding differences near the crossover.
inline double response(double s, double a, double d) {
    double y = std::abs(s);
    double x=y/d;
    if(a*x*x>d) x=std::cbrt(y/a);
    for(int k=0;k<5;k++){
       double aa=a*x*x;
       x+=(y-x*(d+aa))/(d+3*aa);
    }
    return std::copysign(x,s);
}
