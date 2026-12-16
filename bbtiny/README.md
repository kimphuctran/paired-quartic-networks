# Pair prices inside a spatial branch-and-bound search

Both runs use Python 3.12 and only standard-library modules. Run the independent verifier directly to check the archived partitions. The second command reproduces the search and overwrites the local CSV and certificates.

~~~sh
python -B replay_boxes.py
python -B box_price.py
python -B replay_boxes.py
python -B -m unittest -v test_boxes.py
~~~

The search uses floating-point DCA solely to generate feasible trial means from sign-pattern starts. It keeps a single incumbent for both modes. Candidate means, trial contrasts and model coefficients are then treated as rational numbers, including exactly 1/10 for each edge magnitude. All exclusion tests use exact rational arithmetic with scalar roots bracketed on the grid 2⁻⁷². The independent replay uses 2⁻⁸⁰ and does not import the solver or repeat any local search. The displayed CSV values are rounded for readability. Exact fractions are stored in certificates.json.

## The two models

Both models use a=d=1 and b=2 at every site. As in the manuscript, h is the vector of means. The contrast is eliminated separately at each site. Write f(h)=g(h²), k(h)=h g'(h²) and F(h)=sum_i f(h_i)−hᵀJh.

* The pair has diagonal (1/2,4) and edge 1/10. Use lambda=24.356874596805, a rational approximation of the relaxed ratio h₂/h₁, and prices (1/2+lambda/10,4+1/(10 lambda)). The residual matrix diag(w)−J is exactly alpha vvᵀ with alpha=1/(10 lambda), v=(lambda,−1). The root price is an attainable approximation to the optimized bound.
* The triangle has diagonal 4 and edges J12=J23=1/10 and J13=−1/10. The negative product of signs is invariant to sign flips. The optimal common price is 4.1. Indeed, diagonal sign conjugation by (1,−1,1) makes all edges negative. Averaging the permuted feasible price vectors preserves feasibility and cannot decrease the concave dual objective, so one may optimize over constant prices. The minimum feasible constant is the top eigenvalue 4.1. The scalar price objective is nonincreasing. The residual matrix is alpha vvᵀ with alpha=1/10 and v=(1,−1,1). At this price every site individually prefers the same positive magnitude, whose three signed copies cannot sum to zero. Consequently the optimized price bound is strictly inexact.

Stationarity at a coordinate of maximum absolute mean shows that 1+max |h_i|² cannot exceed the largest absolute row sum of J for any nonzero optimum. Thus every global solution lies in [−2,2] in each coordinate. On the positive-edge pair, replacing means by their absolute values cannot increase the objective. On the triangle a simultaneous sign flip preserves the objective. Accordingly the root is [0,2]² for the pair and [0,2] times [−2,2]² for the triangle.

## Two lower bounds on a box

Write I_i for a mean interval and S_i for its image under the square map. The residual matrix of each chosen price is the rank-one nonnegative quadratic alpha vvᵀ.

1. For the restricted pair bound, sum the minima of g(p)−w_i p over S_i. Add alpha times the squared distance from zero to the interval sum of v_i I_i. This is a lower bound since separate minimization can only decrease each contribution.
2. For the Taylor bound take c at the box center, and r_i equal to the half-width. A lower bound m_i for k' on I_i is 1, by the joint strong convexity of the site cost before eliminating the contrast. If g'' is nonnegative at the smallest square p, then g' and g'' are nondecreasing from that point, and one can use g'(p)+2p g''(p). With R_i(c)=k(c_i)−(Jc)_i, the Taylor lower bound is F(c) plus the sum of minima of 2R_i(c)u+(m_i−w_i)u² on [−r_i,r_i]. It follows by dropping the positive semidefinite quadratic in the displacement. An upper enclosure of |R_i| and lower estimates of F(c) and m_i give outward-safe values.

To compute the first bound, the restricted minimum is attained at an endpoint or at an interior stationary minimum. The unique nonnegative root t of t³+(1+3p)t=2 determines each endpoint cost g(p)=p²/2+p−3t⁴/2−(1+3p)t². For an interior stationary point write lambda_i=w_i−1. Eliminating p gives p=lambda_i−3t² and (1+3 lambda_i)t−8t³=2. The increasing branch is the only one that can give an interior minimum, because the sign of g'' at a stationary point is that of 1+3 lambda_i−24t². For the selected prices 1+3 lambda_i exceeds 6, so that branch has a unique positive root below 1/2. When its square coordinate enclosure intersects S_i, include the lower enclosure of 12t⁴−(1+3 lambda_i)t²−lambda_i²/2. This also handles unresolved endpoint equality safely.

## Search, ablation and proof replay

The combined method uses the larger of the two lower bounds at each node. The Taylor control retains the same prices to bound the Hessian but disables the restricted pair bound. Both methods pop the smallest lower bound, bisect the longest interval, choose the first coordinate in a tie, and prune boxes with lower bound at least the incumbent. They stop when the global bracket width is at most 10⁻⁶. The number of nodes counts every evaluated box, including the root and pruned children. The final global bound is the smallest surviving lower bound or the incumbent when the queue is empty.

The combined search evaluates 115 boxes on the pair and 521 on the triangle. The Taylor control evaluates 147 and 623, respectively. The two tiny examples demonstrate finite certification for a positive-edge gap and a frustrated sign pattern. They do not establish a general computational advantage. The optional price-only mode uses substantially more boxes. On these inputs the pair requires 19,031 and the triangle reaches the 200,000-node safety cap without a result.

Each saved leaf code is a bit string from the root, with 0 for the left half and 1 for the right half. The independent verifier checks prefix-freeness, complete binary coverage, the rank-one decomposition, the exact upper objective, every leaf lower bound and the final tolerance. The stronger-bound counts and peak queue are solver statistics, not needed to verify the gap.
