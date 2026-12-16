# A rational directed-edge certificate

For the two-site example with both sites given by a = d = 1 and b = 2, the diagonal couplings are 1/2 and 4 and the edge has weight 1/10. Use the coordinate names x = h₁, t = t₁, y = h₂, s = t₂. The four Gram bases in order are

1. (1, t, x², xy, y², t²)
2. (x, y, xt, yt)
3. (1, s, y², s²)
4. (y, ys)

The first two bases form the degree-two monomials for the directed edge 2 → 1. The last two form the site-2 block. The split uses simultaneous sign reversal of both means. The extra site-1 and homogeneous quadratic blocks may be zero.

For these basis vectors vₖ, the archived witness gives the exact identity

E(x,t,y,s) + 7.415072124322 = ∑ₖ vₖᵀ Mₖ vₖ / 10¹⁶,

where each integer matrix Mₖ is positive definite. The listed feasible four-vector gives an upper bound less than 5.29 × 10⁻¹³ above the displayed lower bound. This certifies a strict improvement over the best pair-only bound and bounds the remaining error. It does not assert equality with the global optimum.

Run **python -B verify.py** from this directory. The standard-library checker compares every coefficient of the objective, verifies all Schur pivots using rational arithmetic, and evaluates the feasible point as decimal rationals. It reads witness.json directly and does not run any numerical solver.

For optional regeneration run **python -B search.py** with NumPy and SciPy. Starting from a positive definite representation of E + 100, the program minimizes the constant minus a positive multiple of the sum of the four log determinants. It restricts Newton updates to the null space of the nonconstant coefficient equations. It then rounds the Gram entries to multiples of 10⁻¹⁶ and corrects one entry per monomial to meet the exact coefficients. Each independent Gram entry contributes to a single monomial. The regenerated certificate is accepted only after the same exact verifier succeeds. Binary floating-point search near the boundary can vary across platforms. The original verified certificate is never overwritten.
