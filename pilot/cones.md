# Radial exclusion and angular subdivision

The pilot in `cones.py` solves the original low-rank problem entirely in floating point. Its inputs are the model coefficients and a tolerance. It uses no stored solution, objective value, proof tree or starting point. The formulas below describe the real-arithmetic argument. The implementation uses double precision, some conservative numerical margins, and a fallback. Trace mode provides a partition with witness data for independent rational checking.

## 1. Restrict the search to a shell

Write \(D=\operatorname{diag}(d_i)\), \(\phi_i(t)=a_i t^4/4+d_i t^2/2\), \(z=U^\top x\), and \(F(x)=\sum_i\phi_i(x_i)-b^\top x-\|z\|^2/2\). At every stationary point, \(a_i x_i^3+d_i x_i=b_i+u_i^\top z\), with \(u_i^\top\) row \(i\) of \(U\). Taking the inner product with \(x\) gives the identity

\[
 \|z\|^2=x^\top D x-3 b^\top x-4F(x).
\]

Suppose \(G=U^\top D^{-1}U\) is invertible. Let \(k=(3/2)U^\top D^{-1}b\). Completing a square and minimizing it under \(U^\top x=z\) yields

\[
 x^\top D x-3b^\top x
 \ \ge\ (z-k)^\top G^{-1}(z-k)-\tfrac94 b^\top D^{-1}b.
\]

For any incumbent value \(W\), every global solution therefore satisfies

\[
 z^\top A z+2B^\top z\ge C,\quad
 A=I-G^{-1},\quad B=G^{-1}k,\quad
 C=-4W-\tfrac94 b^\top D^{-1}b+k^\top G^{-1}k.
\]

When \(A\succ0\) and \(C>0\), this excludes the interior of a shifted ellipsoid. The inequality remains valid for indefinite \(A\). Only a necessary condition at an improving stationary point is used. It need not describe the entire sublevel set.

An outer radius is obtained separately. With \(t=\|x\|\) and \(\sigma=\|U\|_2\), weighted Cauchy–Schwarz implies \(\sum_i a_i x_i^4\ge t^4/\sum_i a_i^{-1}\). The stationary equation implies
\(t^3/\sum_i a_i^{-1}+(\min_i d_i-\sigma^2)t-\|b\|\le0\) for \(t>0\).
Use \(R=\sigma\) times an upper bracket on the largest nonnegative root. The code doubles the upper endpoint and then bisects 40 times. In particular \(\|z\|\le R\).

## 2. Intersect each simplicial cone with the shell

The initial cones are signed orthants. Each has unit generator columns \(V=[v_1,\dots,v_r]\). All generators of a descendant stay in the same closed orthant. In the representation \(z=Vt\), \(t\ge0\), put \(\rho=\sum_jt_j\). With \(e=V\mathbf1/\|V\mathbf1\|\) and \(\mu=\min_j e^\top v_j>0\), it follows that \(\mu\rho\le\|z\|\) and \(\rho\le R/\mu\).

Let \(p\) be any positive upper bound on the entries of \(V^\top A V\) and \(q=\max_j(B^\top v_j)\). The inner exclusion gives \(p\rho^2+2q\rho\ge C\). If \(C>0\), take
\[
 \rho_-=\frac{\sqrt{q^2+p C}-q}{p},\qquad \rho_+=R/\mu .
\]
For \(C\le0\), use \(\rho_-=0\). The code clips the inner radius to the outer one in an empty intersection, then widens the interval slightly. Taking the smallest and largest entries of \(u_i^\top V\) and multiplying by both endpoints gives a bounding interval \(I_i\) for \(u_i^\top z\) after taking the minimum and maximum of those products. Add \(b_i\) to reach the interval for the conjugate argument.

## 3. Prove a target bound or split

At any anchor \(c\), including one outside the cone, let \(s_i=b_i+u_i^\top c\), \(y_i=\psi_i(s_i)\), where \(\psi_i=(\phi_i')^{-1}\). Set
\(w_i=\psi_i(\operatorname{clip}(-s_i,b_i+I_i))\). The scalar Taylor remainder ratio from the original C3-DC row bound gives
\[
 C_i=\frac{d_i+a_i(y_i^2/2+y_i w_i+3w_i^2/2)}
 {[d_i+a_i(y_i^2+y_i w_i+w_i^2)]^2},\qquad
 K=I-U^\top\operatorname{diag}(C_i)U.
\]
The ratio derivative with respect to the second argument has sign opposite to that of \(y_i+w_i\), even when the anchor is outside the interval. Thus for every admissible stationary point in this cone,
\(f(z)\ge f(c)+g^\top(z-c)+(z-c)^\top K(z-c)/2\),
where \(f(z)=\|z\|^2/2-\sum_i\phi_i^*(b_i+u_i^\top z)\) and \(g=\nabla f(c)\).

For target \(L=W-\varepsilon\), form
\[
 H=\begin{pmatrix}
 2(f(c)-L)-2g^\top c+c^\top Kc & (g-Kc)^\top V\\
 V^\top(g-Kc)& V^\top K V
 \end{pmatrix}.
\]
Copositivity of \(H\) suffices because the homogeneous vector \((1,t)\) is nonnegative. It bounds every potentially optimal point in the cone by \(L\). The homogeneous quadratic itself is tested over the whole cone. Its validity as a minorant was needed only within the restricted projected intervals.

For a real symmetric matrix \(H\), noncopositivity is equivalent to the existence of a nonsingular principal block \(H_{JJ}\) with \(H_{JJ}^{-1}\mathbf1<0\) componentwise. To see the forward implication, minimize \(v^\top H v\) on the unit simplex and choose an optimizer with smallest support \(J\). Its value \(\lambda\) is negative, and \(H_{JJ}v_J=\lambda\mathbf1\). Any null vector of \(H_{JJ}\) sums to zero by symmetry, so movement along it preserves both feasibility for small steps and the value until a component vanishes. Minimality of support rules out this possibility. Conversely, negating the specified solution produces a positive vector of negative quadratic value. The code tests supports of sizes one and two directly and the remaining systems in batches, after positive diagonal scaling and a small downward shift. Numerically ambiguous systems can trigger subdivision.

A successful cone is discarded. An unresolved cone is bisected along a longest generator edge by replacing each endpoint in turn by the normalized sum. Both children cover their parent since either endpoint can have the smaller coefficient. If an incumbent improves, the new target can only decrease, preserving all previously successful tests. If the angular search closes, a global minimizer was among the admissible points and the returned objective gap is at most \(\varepsilon\) in exact arithmetic.

## 4. Search policy, fallback and reproducibility

Start at zero, at both signs of every coordinate axis times \(R\), and at all signed orthant centers normalized to radius \(R\). Apply four reduced fixed-point steps then at most 22 damped Newton steps. The reduced Hessian is shifted to have minimum eigenvalue at least 0.09, and a failed trial reverts to a fixed-point step. Keep the best feasible lift. For each cone, try the anchor maximizing its inner product with the unit cone center, then the cone center rescaled to the incumbent projection norm. At depth four, refine surviving directions once more as a batch.

There is no assumption of unconditional finite angular closure. Rank above three, ill-conditioned \(G\), failed arithmetic, an unresolved one-dimensional cone, or exceeding 2,048 cones or depth 14 invokes the original hybrid box search with the best available point. Its return flag must still be checked.

Run the included cone benchmark script with Python and NumPy 2 from the package root. The script reads only \(U,a,b,d\) from the 40 original case files. Each solver is rerun three times in a rotated order with one BLAS thread. All three receive the same internal tolerance \(0.95\times10^{-6}\). The comparison includes original hybrid boxes, the cone algorithm with the inner radius set to zero, and the full shell. It includes point generation and all fallback time. Per-case times are medians. A cone and a box entail different operations. The timing comparison includes vectorization gains and excludes independent proof replay.

The stored run used 1,466 cones and 2,221 anchor tests with zero fallbacks. Disabling the inner exclusion required 3,244 cones plus nine box fallbacks. The original implementation evaluated 8,650 boxes. The median of per-case ratios of box time to shell time was 6.25, with a median of 42.43 for the ten rank-three instances. This pilot used the original development set and cannot establish general speed dominance or independent external validity.

## 5. Partition witnesses for exact replay

Run `python -B export_cones.py` from the package root to regenerate the angular proof candidates. This pass is separate from the timed benchmark. The internal search aims for a gap of 0.95 times the exported tolerance. It enlarges the spectral upper bound and the outer radius slightly and widens the radial intervals to leave room for rounding differences.

A proof candidate contains the inputs, the best feasible x, the tolerance, a spectral upper bound lam, the outer radius R, and the roots of the orthant trees. Interpret each stored floating-point constant as its exact binary value. Orthant signs appear in lexicographic order, negative first. A split stores distinct column indices i and j, a positive scale and its two child trees. Replace column i in the left child and column j in the right child by scale times the sum of those two parent columns. This preserves coverage exactly without assuming that the reconstructed columns have unit norm. Each terminal node records a reduced anchor z and lower and upper radial endpoints lo and hi.

Recheck the spectral bound by positive semidefiniteness of lam times the identity minus the Gram matrix. For the cubic radius test, require a positive J equal to R squared divided by the product of lam and the sum of reciprocal quartic coefficients, plus the minimum d minus lam. Then check that J squared times R squared is at least lam times the squared norm of b. Check the outer radial endpoint by squaring the positive generator projection inequality from section 2. Check any positive inner endpoint by substituting it in the scalar quadratic and requiring that its value is no larger than C. The final incumbent can replace all earlier incumbents because improvements increase C and decrease the objective target.

When reconstructing a leaf, enclose the scalar inverse derivatives at the anchor argument and the reflected projected argument. A slope enclosure contributes an error proportional to the maximum distance between the anchor argument and either endpoint of the projected interval. Using its halfwidth without accounting for the anchor location would be unsafe. Verify copositivity using the exact principal-support condition of section 3. A numerical run alone cannot substitute for these checks.

The implementation of these checks is in verify_cones.py. Run python -B replay.py to verify all 40 angular certificates.
