# Cold protocol and error analysis

Run make, then python -B replay.py from this directory. The CSV gives the original wall times, 18 batches per solver per problem. Run python -B compare.py to measure new timings in a copy. Run python -B stats.py to print the matched summaries.

All six solvers receive only the coefficients. Each timed solve validates the parameter range, computes its common positive starting point, evaluates the objective and applies the same test to the start and every accepted iterate. The supplied tolerance is built into the test. The timer excludes construction of synthetic data and separate exact rational auditing. There is no reference objective in the C++ interface. The initial contrast is recovered by the same scalar cubic routine in every method. All other solver formulas, data, method names and batching rules are those of the warm study. A failure to validate the input or to converge is returned as an error. Replaying a reported case independently validates each endpoint by exact dyadic evaluation and a rational pair-price lower bound.

## Domain

The code checks a path of at most 4096 sites with positive edges. It uses round-to-nearest IEEE binary64 with gradual underflow and no unsafe math optimizations. Assume finite arithmetic and that the inputs are the stored binary numbers. As in the manuscript, let A²=d/a, beta=b/(d A), and let j be the diagonal of J. The polynomial input tests have slack implying a≥0.7, d≥0.85, beta in (0,2.001], j/d≥3.1249 and (j+sum of incident edges)/d≤3.55. In particular b²a≤4.001d³ before the small rounding allowance. A passing candidate satisfies 0<h≤3 and h−|t|≥1.05 A. The code tests a(h−|t|)²≥1.103 d with positive difference.

For these data a global positive solution with H=h/A>1.36 exists. To see it, the normalized contrast at H=1.36 is less than 0.302, since 0.302(1+3·1.36²+0.302²)>2.001. The normalized g' at this point is below 3.1249. For p≥A² we have g''/a>1/8 by the contrast bound T(1)<0.475. The high root of g'(p)=w for w≥j beats zero. In normalized units, the trial H=1,T=1/2 minus the optimized zero cost is convex in beta because the latter is an infimum of affine functions. At w/d=3.1249 the differences at beta=0 and 2 are −0.59365 and −0.09365. The derivative 2T(0)−1 is below 1.01 up to 2.001, so the trial wins throughout. Thus each high root is the unique global minimizing square.

Minimize the reduced objective over the closed orthant h≥1.36 A. Coercivity gives existence, and the negative derivative on each lower face ensures an interior stationary point. The prices w=(Jh)/h then give equality in the global lower bound. This minimizer satisfies x±=h±t>1.058 A.

## A sufficient stopping rule

On the entire convex region x±≥1.05 A, the Hessian of E in the original x variables is the diagonal d+3a(x±)² minus J tensored with the two-by-two matrix of halves. The smallest eigenvalue is at least 0.85(1+3·1.05²−3.55)>0.64 by row dominance. This region contains both a global minimizer and the accepted candidate. Write

    q_i = h_i [d_i + a_i (h_i²+3t_i²) − j_i] − sum_{k≠i} J_ik h_k
    s_i = t_i [d_i + a_i (t_i²+3h_i²)] − b_i .

The original gradient has entries q_i ± s_i. Minimizing the quadratic lower model at the candidate gives E−E* ≤ sum(q_i²+s_i²)/0.64.

The floating-point test requires the computed sum to be ≤5.9·10⁻⁷. The coefficient guards imply that every monomial sum in an accepted residual evaluation has absolute sum below 250, including both neighbors. There are fewer than 24 arithmetic operations along any term. With u=2⁻⁵³ the forward error 250·24u/(1−24u) is below 10⁻¹². The same estimate covers slack in the polynomial guards, with an additional allowance for decimal rounding. Even including subnormals a bound 10⁻¹⁰ per residual suffices. Subnormal rounding before propagation adds at most 24·24²⁴·2⁻¹⁰⁷⁴ per expression. Squaring and summing nonnegative terms with at most 8192 components incurs a relative factor below 1+10⁻¹⁰ in bounding the exact sum of squares of computed residuals from above, plus an absolute underflow allowance below 10⁻³⁰⁰. Thus the exact residual norm is at most

    sqrt((1+10⁻¹⁰)·5.9·10⁻⁷ + 10⁻³⁰⁰) + sqrt(8192)·10⁻¹⁰ < 0.000769.

Squaring and dividing by 0.64 gives less than 10⁻⁶. Exact offline replay is independent of the forward error analysis.
