# Directed gains at fixed degree

All certificate decisions use fractions of integers from the Python standard
library. Decimal output is for display. Keep assertions enabled.

~~~sh
python -B uniform.py
python -B gain.py
python -B -m unittest -v test_gain.py
~~~

## Uniform bound

The coefficients in Appendix A are coded in uniform.coefficients. The variable
is y, which is the squared mean divided by 3 at the anchor and by 75/49 at
the partner. For A, B, C and D the function power obtains the coefficients in
X by exact forward differences at consecutive integers, using the degree
bounds in Appendix A. A further difference must vanish. Transforms then
clear the denominators of the maps to the quadrant. The 18 checks cover
the full interval 0 <= X <= 1/4, including the limits at infinity. Fifteen
have nonnegative coefficients. For the other three, rect checks every
coefficient of the quadratic discriminant with reversed sign, as well as
the claimed rational lower thresholds. crosscheck compares the formulas
with a direct construction from the path proof at three rational inputs.
This extra test does not enter the proof over the continuous interval.

## A path of length one before the selected edge

In gain.py a zero tag means the anchor. A positive tag r means the second
type with squared mean (75/49) r^2 and rho = 1/r^2. The routine prepare
builds the site polynomials using s = z^2 for paths entering i, with
xi = rho_j. It takes the ratio lambda/Delta as its last argument.
For the example in Section 3.3 run the following in this folder.

~~~python
from fractions import Fraction as Q
from gain import certify
scale, improvement = certify([0,Q(7,8),Q(3,4)], Q(1,8), Q(1,256))
assert improvement == Q(169,388962)
~~~

The vertices are k, i, j in order. With gap Delta = 208/441, the program
adds lambda Delta/6 to each of the three modified site residuals. Their
nonnegativity leaves lambda Delta/2 as the certified gain. For general
paths the allowance at each of N sites is lambda Delta/(2N).

For a polynomial A s^2 + B(t) s + C(t), A > 0, s >= 0, it suffices to
show C >= 0 and either B >= 0 or 4AC - B^2 >= 0 at each t. On each half-line
set t = +/- u/(1-u) and multiply each of these three tests separately by
(1-u)^4. For a polynomial P with power coefficients p_i, the transformed
degree-four Bernstein coefficients are (+/-1)^i p_i / binom(4,i).
halve uses exact de Casteljau subdivision at the midpoint. A leaf is
accepted only if all coefficients for C and all coefficients for at least
one of the other two tests are nonnegative on it. The endpoints include
the limits. A depth limit or an unsuccessful trial never certifies a
gain. The optional automatic step starts at lambda = Delta and halves it
until this test succeeds, with a finite trial cap. The extra rows printed
by gain.py are illustrative calculations and are separate from the proof
of the uniform matching result.

The regression tests cover contact values, both orientations of path
entry in the transfer identity, the three-site gain, synthetic negative
polynomials, the coefficient conversion and rejection of a decreasing arc.
