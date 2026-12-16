# Matched sparse-network comparison

Run from this directory on Linux. A C++17 compiler and Python with NumPy suffice. The original measurements used g++ 14.2, Python 3.12 and NumPy 2.3.5. All kernels are single-threaded. The Makefile enables native instruction selection and disables floating-point contraction. Do not enable unsafe math optimizations.

~~~sh
make
python -B replay.py
python -B stats.py
~~~

The replay regenerates the coefficients and returns to the same target once per algorithm per problem. It checks each final cost in exact dyadic arithmetic against a rational lower bound and compares results to the archived CSV. Differences in the last bits or the update count across math libraries are flagged separately from failures of the gap test. The script does not check the accuracy of the original wall clock. Run the following in a working copy to overwrite timings.csv with new measurements.

~~~sh
python -B compare.py
python -B stats.py
~~~

## Inputs

Each of the five path lengths 16, 64, 256, 1024 and 4096 has 20 cases. A site has two scalar variables. Let d, A, beta, c and e denote the diagonal quadratic, scale, normalized field, normalized diagonal coupling and adjacent coupling. Draw vectors in this order, with the last vector of length m minus one. Their grid minima are (224,240,464,800,2) and maxima are (288,272,512,856,16). Divide all grid values by 256. Set a=d/A², b=d A beta and j=d c. Seed the NumPy default generator with offset + 10m + k, indexing k from zero in each group.

* original, offset 160000, four draws per size, independent discrete uniform coordinates on each closed integer interval.
* fresh, offset 410000, eight further draws per size using that same law.
* corners, offset 510000, four cases. For the first two select either endpoint independently at each coordinate with equal probability. For the other two alternate minima and maxima. Choose the minima at zero-based index parity (0,1,1,k−2,0), respectively.
* cluster, offset 610000, four cases. Repeat the vectors (224,240,512,800,16), (288,272,464,856,2), (256,256,488,828,9), (226,270,510,802,14), respectively. In the last two cases perturb each coordinate independently by a uniform value between −0.01 and 0.01 in grid units before division by 256.

## Controls

Each method receives the same precomputed positive starting vectors and the same stopping threshold. In compare.py a separate NumPy calculation constructs a reference point. verify_pairs.py checks it by exact integer and rational arithmetic to obtain L. Only the scalar target float(L) + 0.999 × 10⁻⁶ is used by timing.cpp for stopping, at the starting state and after each accepted update. No reference coordinates, prices or search directions pass to the timed code.

1. DCA solves each scalar tangent subproblem.
2. BDCA continues from the tangent response along the forward ray using the endpoint and real stationary candidates of the quartic.
3. AA1-DCA applies depth-one Anderson extrapolation to DCA. The least-squares coefficient uses the mean residual alone because the DCA map only depends on the means. Both output vectors are extrapolated. If the trial raises the previous objective, take the basic DCA response.
4. PN recovers the optimal contrasts after each exact tridiagonal Newton step for the reduced problem.
5. Full solves the full Newton equations by eliminating the contrast steps exactly, solving the tridiagonal Schur complement and back-substituting.
6. Block inverts the two-by-two diagonal site blocks of the full Newton matrix simultaneously, retaining all edge interactions in the residual. Each site uses one reciprocal, without a sequential tridiagonal solve.

For all scalar cubic responses the previous scalar solution initializes four Newton corrections. A residual check triggers a generic scalar routine if needed. No iteration cap was hit. The number of updates excludes initialization. The timing includes allocations, copying in the supplied state, objective evaluation at every accepted iterate, and returning the solution. Input construction, reference computation, checking and the Python interface are outside the clock.

## Timing and verification

After one warm-up per case and method, 18 batches rotate the order through all six positions three times. Each batch executes 4096/m complete solves from the same initial state. The C++ steady clock measures each batch, and its duration divided by the batch size gives one observation in milliseconds. Use each method's median per case, then form matched ratios. Repeated inputs favor cache reuse, especially for small instances. Times refer to this implementation and hardware. Results should not be read as a lower bound for competing methods.

All endpoint vectors are checked against the first run for deterministic agreement. The final objective is evaluated outside the clock using a common integer grid for all binary64 inputs and returned coordinates. The gap_upper column rounds the exact difference from L upward. Each entry must be at most 10⁻⁶. Reproduction regenerates the vectors instead of storing copies of all 600 outputs.
