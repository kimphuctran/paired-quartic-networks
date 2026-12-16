# Hybrid schedules for DCA and Newton on the paired path family

This directory compares nine schedules on exactly the 100 synthetic paths used in the main comparison. All schedules are defined below. Their names label the update sequence chosen for this experiment. They do not designate external implementations or claim to reproduce algorithms for other constrained models.

## Reproduction

Run in this directory on Linux with a C++17 compiler and Python with NumPy. The archived runs used g++ 14.2, Python 3.12 and NumPy 2.3.5. The Makefile enables native instruction selection and disables floating-point contraction. Do not enable unsafe arithmetic optimizations.

~~~sh
make
python -B replay.py
python -B stats.py
~~~

The replay regenerates the data and solves each problem once with each method. It checks every endpoint cost by exact integer arithmetic against an independent rational lower bound and compares the numerical results with the archived CSV. Differences arising from the platform or math library are counted separately from failures of the gap test. The replay does not validate previous wall times. Run the following in a working copy to overwrite timings.csv with new measurements.

~~~sh
python -B compare.py
python -B stats.py
~~~

## Primitive updates and schedules

Ordinary DCA linearizes the coupling and solves the scalar tangent subproblems. Full solves the full Newton equations by eliminating the contrast steps exactly, solving the tridiagonal Schur complement and back-substituting. PN updates the means by reduced Newton and recovers the optimal contrasts. PN is invoked only at the initial state, at another PN output, or after DCA, which returns optimal contrasts for its output means in exact arithmetic. Block inverts the two-by-two diagonal site blocks of the full Newton matrix simultaneously, retaining all edges in the residual.

| CSV key | Schedule |
|---|---|
| Block | Repeat block-Jacobi Newton |
| DCA-Full | One ordinary DCA update, then repeat full Newton |
| DCA-PN | One ordinary DCA update, then repeat reduced Newton |
| DCA-Block | One ordinary DCA update, then repeat block-Jacobi Newton |
| Cycle-Full | Alternate ordinary DCA and full Newton starting with DCA |
| Cycle-PN | Alternate ordinary DCA and reduced Newton starting with DCA |
| Cycle-Block | Alternate ordinary DCA and block-Jacobi Newton starting with DCA |
| PN-DCA | One reduced Newton update, then repeat ordinary DCA |
| DCA | Repeat ordinary DCA |

Counts in the CSV refer to primitive updates. A full cycle comprises two such updates, with the option of stopping after the first one if the test passes. Every scalar response after initialization starts with four Newton corrections from the previous iterate and includes a residual guard with fallback to the generic cubic routine.

## Relation to Newton on the DCA fixed-point equation

For the original variables write E(X) = g(X) − Xᵀ K X / 2. The convex part g includes the fields. Let Y = T(X) be the DCA response, so ∇g(Y) = K X. Write Q = ∇²g(Y). Then T′(X) = Q⁻¹ K and ∇E(Y) = K(X − Y). On the positive region where the matrices are nonsingular, the Newton update for the residual X − T(X) is

    X − (I − Q⁻¹ K)⁻¹ (X − Y)
      = Y − (Q − K)⁻¹ K (X − Y)
      = Y − [∇²E(Y)]⁻¹ ∇E(Y).

Consequently each completed Cycle-Full pair equals one Newton update on the DCA fixed-point equation in exact arithmetic. With the means alone, the DCA response v to h solves k(v) = J h, where k is half the mean gradient of the contrast-minimized convex part. Substitute v, h, k′(v) and J for Y, X, Q and K to obtain the corresponding identity for Cycle-PN. Neither identity applies to the single-prefix schedules after the first completed pair.

## Timing and validation

The C++ interface receives coefficients only. Each timed solve includes coefficient validation, the common starting-point calculation, allocation, objective evaluation and the same sufficient stopping test at initialization and after each primitive update. The test and rounding margins are in CHECK.md. No reference objective, reference point or precomputed threshold is supplied to the solver. Each case rotates the nine methods through every position twice in 18 timed batches following one warm-up per method. Each batch executes 4096/m complete solves on the same input. This permits cache reuse. Each reported time is the median of 18 per-solve times. Ratios divide each comparator's median by the matched Block median before aggregating across cases.

The benchmark computes the independent rational bound only after the timed calls. It checks that all returned coordinates agree exactly between repeated batches. The final objective is evaluated outside the clock using a common integer grid for all binary64 inputs and returned coordinates. The gap_upper column rounds the exact difference from the rational lower bound upward. Each entry must be at most 10⁻⁶.

## Test family

Each of the five path lengths 16, 64, 256, 1024 and 4096 has 20 cases. A site has two scalar variables. Let d, A, beta, c and e denote the diagonal quadratic, scale, normalized field, normalized diagonal coupling and adjacent coupling. Draw vectors in this order, with the last vector of length m minus one. Their grid minima are (224,240,464,800,2) and maxima are (288,272,512,856,16). Divide all grid values by 256. Set a=d/A², b=d A beta and j=d c. Seed the NumPy default generator with offset + 10m + k, indexing k from zero in each group.

* original, offset 160000, four draws per size, independent discrete uniform coordinates on each closed integer interval.
* fresh, offset 410000, eight further draws per size using that same law.
* corners, offset 510000, four cases. For the first two select either endpoint independently at each coordinate with equal probability. For the other two alternate minima and maxima. Choose the minima at zero-based index parity (0,1,1,k−2,0), respectively.
* cluster, offset 610000, four cases. Repeat the vectors (224,240,512,800,16), (288,272,464,856,2), (256,256,488,828,9), (226,270,510,802,14), respectively. In the last two cases perturb each coordinate independently by a uniform value between −0.01 and 0.01 in grid units before division by 256.
