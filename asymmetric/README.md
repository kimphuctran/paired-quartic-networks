# Weighted asymmetric quartic blocks

The numerical candidate finder, unrestricted certificate, and sign-conditional certificate are independent parts of this experiment. A small fixed-point residual alone does not establish a global bound.

## How to reproduce

Run from the extracted asymmetric directory. These commands require only the Python standard library. They read the 15 candidate files in proofs, regenerate audit.csv and signed.csv in the working copy, and test the certificate logic.

~~~sh
python -B verify_blocks.py
python -B signed_path.py
python -B -m unittest -v test_blocks.py
~~~

To regenerate the instances and candidate vectors, use Python 3.12.16 and NumPy 2.3.5 and first run the following command. This replaces the 15 JSON files and updates.csv in the working copy. Then repeat the three commands above.

~~~sh
python -B blocks.py
~~~

The tests include enumeration of all 256 sign patterns for the smallest conflict instance to check the dynamic program, independent primal evaluation, exact scalar bracketing and rejection of an invalid weight or perturbed candidate.

## Generator and optimization

The objective is

$$
\sum_{i,\ell}\pi_{i\ell}\left(\frac{a_{i\ell}}{2}x_{i\ell}^4 + d_{i\ell}x_{i\ell}^2 - 2b_{i\ell}x_{i\ell}\right)-h^\top Jh,
\qquad h_i=\sum_\ell\pi_{i\ell}x_{i\ell}.
$$

Five families indexed by $k=0,\ldots,4$ have 8, 12 and 16 sites each. The NumPy default_rng seed is $186000+1000k+m$ for $m$ sites. Families 0, 1, 2 use blocks of size 2, 3, 4 respectively. Families 3 and 4 cycle through sizes 2, 3, 4 starting with the pair. Every quartic and quadratic coefficient is a separate integer draw from [240,272] divided by 256. The field centers are (2.125, −1.8125), (2.125, 0.1875, −1.8125), and (2.0625, 2.1875, −1.875, −1.75). Each component receives independent integer jitter from [−8,8] divided by 256. The conflict family additionally subtracts 0.5625 from each field at zero-based index $m/2$. Family seeds are distinct. These are synthetic illustrations rather than matched perturbations of identical data.

Even-numbered sites have equal weights. On odd sites the integer masses are drawn from [63,65], with the first mass changed to 63 (or 65 if already 63) when all draws coincide. Normalize each site's masses by their sum. The exact verifier uses rational weights. There are 180 sites and 90 unequal-weight sites across all 15 examples. Diagonal interactions and nearest-neighbor edges are independent integer draws from [896,992] and [12,32], respectively, divided by 256. The tridiagonal matrix is strictly diagonally dominant and positive definite.

For $f_i(h)=\sum_\ell \pi_{i\ell} R_{i\ell}(b_{i\ell}+(Jh)_i)$, $R(t)$ solves $aR^3+dR=t$. Ordinary DCA updates $h$ to $f(h)$. The candidate solver uses Newton's method on $h-f(h)$, with the derivative $R'=1/(3aR^2+d)$. Both use the same start and stop when the infinity norm of $f(h)-h$ is below $10^{-13}$. Counts exclude initialization. For the small dimensions considered, the Newton linear system is solved with a dense NumPy call. No runtime or per-iteration complexity advantage follows from the reported update counts.

Each JSON contains the model and the Newton candidate x from a constant positive mean of 2.25. When at least one weighted field is negative, another solve starts at $2.25\,\operatorname{sign}(\sum_\ell\pi_{i\ell}b_{i\ell})$ and its candidate is stored as x_signed. This changes exactly one sign in each conflict instance. On the other 12 examples this field-based rule already gives the positive start. updates.csv contains the 18 numerical runs and the maximum absolute difference between the recovered Newton and DCA solutions.

## Certificate logic

Write $v=|\widehat h|$ for the candidate mean magnitudes, $\omega_i=(Jv)_i/v_i$ and $\Omega=\operatorname{diag}(\omega)$. Nonzero means and positive prices are required for these choices. Nonnegative off-diagonals imply $\Omega-J\succeq 0$ by the edge-square identity. For any anchor $y$, put $g=Jy-\Omega y$. Then

$$
-h^\top Jh\ge -h^\top\Omega h-2g^\top h+g^\top y
$$

by expanding the nonnegative quadratic on $h-y$. The unrestricted audit takes $y=\widehat h$. Each site's shifted field is $b_{i\ell}+g_i$ and the additive constant is $g_i y_i$. For a fixed sign orthant $s$, the stronger audit sets $y_i=s_iv_i$. In this case $g_i=\sum_{j\ne i}J_{ij}v_j(s_j-s_i)$. A site lower bound is

$$
g_i y_i +\min_{s_i z\ge 0}
\left\{\omega_i z^2+\sum_\ell\pi_{i\ell}q_{i\ell}(b_{i\ell}+g_i+\omega_i z)\right\},
\qquad
q(t)=\min_x\{a x^4/2+d x^2-2tx\}.
$$

Indeed $-\omega_i h_i^2$ is the minimum over the same half-line of $\omega_i(z^2-2zh_i)$ when $s_ih_i\ge0$. After introducing $z$, relax the sign restriction on the block variables so that the minimum separates into the scalar terms. The single-anchor calculation instead lets $z$ range over the full real line.

Double $R$ from one until $a_{\min}R^3>\max_\ell|b_{i\ell}+g_i|+\omega_iR$. At a joint optimum, $z$ is the projection of the weighted mean onto the permitted line or half-line. Thus $|z|\le X=\max_\ell|x_{i\ell}|$ and $a_{\min}X^3\le\max_\ell|b_{i\ell}+g_i|+\omega_iX$, forcing $X<R$. This proves the search interval.

Each $q$ is concave as an infimum of affine functions. Its value equals $-3au^4/2-du^2$ at the nonnegative root $au^3+du=|t|$. Integer bisection on the $2^{-64}$ mesh encloses that root. Secants through lower endpoint bounds of the concave part, plus $\omega_i z^2$, admit a rational minimum on each interval. Subdivide until the lower bound is within $10^{-6}/m$ of the local incumbent contribution in the unrestricted test, or within $10^{-6}/(2m)$ of the smallest sampled local upper bound in the conditional test. A 2,000-split limit per factor causes an inconclusive outcome or exception if exceeded. No archived case exceeds it. All reported global gaps compare the exact feasible objective with the combined rational lower bound. Stored floating-point numbers refer to their exact binary values.

The path calculation has two boundary factors of four sign choices each and $m-2$ interior factors of eight choices each. The recurrence minimizes the sum of factor bounds by retaining the last two signs. It covers all sign patterns including the boundaries of orthants. Arithmetic for combining the factors is linear in $m$. The scalar subdivision count depends on the data.

## Results and limitations

| Family | Instances | Newton updates | DCA updates | Certificate used | Largest gap upper bound |
|---|---:|---:|---:|---|---:|
| Positive weighted field means | 12 | 4 | 33–35 | Single anchor | 6.791 × 10⁻⁷ |
| Conflicting weighted field means | 3 | 4 | 35–37 | Sign-conditional path recursion | 2.211 × 10⁻⁷ |

The table uses the field-based start. The positive-start controls for the three conflicts converge to worse points, as shown by exact feasible improvements above 0.4267, 0.8455 and 1.3897. The unrestricted test fails on both candidates for each conflict. Its price_deficit_lb records a lower bound on the gap between the candidate and this particular relaxation, using a sampled local witness. This alone does not show actual candidate suboptimality. The independent primal comparison is in initial_suboptimality_lb. The sign-conditional audit instead certifies the improved points in signed.csv. None of the observed counts, start behavior or certificate success rates implies universal dominance.
