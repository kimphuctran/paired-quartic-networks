# Local bounds on connected networks

For each n in {5,12,25} construct n anchors along a path with normalized
edge weights 1/32 and attach a distinct partner to each by an edge of weight
1/4. Use the coefficients of the matching theorem, with x_j = j/(4n).
At each vertex p denotes the relaxed square. With U = diag(sqrt(p)) the
physical coupling matrix is diag(w) - U^-1 L U^-1, where L is the weighted
Laplacian. All polynomials used here have rational coefficients in z=h/sqrt(p)
and t. The condition 2 sum(weight) < w p holds at every vertex.

The objective minus L2 consists of the n nonnegative local objectives
R_partner + R_anchor + (z_partner - z_anchor)^2/4, plus the nonnegative
anchor path terms. Rank matching edges by x_j. For either bounding method
retain the local lower bounds on selected edges and zero on all other
terms. Each trial point is rational and the reported upper bound includes
all anchor path terms. A fraction in summary.csv is the improvement divided
by this feasible upper bound minus L2. It is a lower estimate of the
fraction of the true gap recovered. The SDP and subdivision methods use
the same disjoint local problems and the same feasible points.

## Reproduction

Run in this directory with assertions enabled.

~~~sh
python -B experiment.py
python -B -m unittest -v test_scale.py
~~~

The first command uses only the Python standard library. It checks each
rational polynomial identity and all positive Gram pivots. It also checks
that each set of binary strings is a complete subdivision and recalculates
its lower bound. It verifies both local tolerances, then reconstructs the
network summary. To regenerate all records and clock observations in a
separate working copy with NumPy and SciPy installed, run

~~~sh
python -B experiment.py --measure
~~~

The Gram basis is specified by gram/verify.py. Here x,t denote normalized
partner mean and physical contrast, and y,s denote normalized anchor mean
and physical contrast. sdp.py minimizes the Gram constant on the affine
space matching all nonconstant coefficients. Newton iterations with a
log determinant barrier start from positive definite Gram matrices.
At each stage the barrier weight is 5/4^k. A common-denominator projection
satisfies the exact coefficient equations. model.gram_bound checks all
pivots by fraction-free elimination and returns the rational remainder.
The remaining local gap must be at most 10^-7.

Subdivision operates on [0,2]^2. Absolute means suffice. At the larger
normalized mean z >= 2 the positive site derivative follows from
d + p z^2 > w, and the edge derivative is nonnegative. At a local minimum
both normalized means therefore lie in the stated box. For each mean
interval the restricted site minimum is at an endpoint, at the high
stationary minimum (physical square q or 3) or at zero. Restricting the
edge square separately gives the price bound. The Taylor bound uses the
midpoint and drops the nonnegative quadratic edge remainder. In physical
units a lower bound for half the site curvature before the price tilt is
d by strong convexity. If g'' >= 0 at the smallest square P, one can use
g'(P)+2P g''(P). Subtract w and multiply by the relaxed square to obtain
the normalized curvature bound. Scalar roots are enclosed on a 2^-72 grid.
The larger bound is used for each box. The search bisects the longest
side of the most promising box until its lower bound reaches the trial
value minus 10^-7. The verifier checks the complete leaf partition.

Five repetitions alternate the order of the two searches. The site cache
is cleared before each search. Timings use perf_counter_ns, with one warm-up
on the first pair before the sweep. The shared input, Gram basis setup,
trial generation and archive replay are outside the clocks. SDP timings
include projection and the positivity check. Aggregate times sum per-edge
medians. Reproduction host for these experiments and the coupling sweep
was an Intel Xeon Platinum 8573C with one CPU in the process affinity mask.
The reported cost is for decomposed searches on selected edges. A joint
network SDP would also optimize allocations across shared sites.
