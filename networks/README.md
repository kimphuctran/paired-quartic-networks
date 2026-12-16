# Graph extension of paired Newton

This self-contained supplement compares updates on 36 heterogeneous synthetic graphs. It reports objective errors, objective ordering and update counts. The sparse direct factorization used here can incur fill-in. These counts do not measure elapsed time or establish a runtime comparison.

## Reproduce the checks

Run the following from the networks directory on an extracted copy. The first command verifies the supplied archives and regenerates graphs.csv and trajectories.csv with Python's standard library. The second runs tests including an independent objective calculation, a corrupted sign cycle, a changed start and a false endpoint.

~~~sh
python -B verify_network.py
python -B -m unittest -v test_graphs.py
python -B verify_network.py proofs/random_1024_3.json.gz
~~~

To regenerate the coefficients and solve again, use Python 3.12.16 with NumPy 2.3.5 and SciPy 1.17.0, then run the following. The commands overwrite the archived states and tables in the working copy.

~~~sh
python -B graphs.py
python -B verify_network.py
~~~

## Design

For each topology index $g$ in {0, 1, 2} (square nearest-neighbor grid, star, random sparse graph), number of sites $m$ in {64, 256, 1024}, and level $k$ in {0, 1, 2, 3}, use NumPy default_rng with seed $848000+100000g+10m+k$. Each site has two scalar decision variables. The random graph starts with a recursive tree, connecting vertex $i$ to a uniformly chosen earlier vertex. Add uniform random distinct undirected pairs until there are $3m$ edges. All graphs are connected.

The site parameters $d,A,\beta,c$ are independent integers divided by 256, chosen uniformly from [225,287], [241,271], [465,511] and [801,855], respectively. Set $a=d/A^2$, $b=dA\beta$, and $J_{ii}=dc$. This choice avoids ambiguous rounding near the endpoints of the coefficient intervals. Independently sample the magnitude of each undirected edge uniformly on [0.25,1) and multiply all by a common scale to target the maximum normalized row sum

$$
\rho=\max_i\sum_{k\ne i}\frac{|J_{ik}|A_k}{d_i A_i}
$$

near 0.05, 0.10, 0.15 and 1.50 respectively. These are levels 0 through 3. At levels 1 and 3, independent signs $s_i$ multiply the edge weights by $s_i s_k$. Thus 18 cases have negative edges. Changing coordinates to $s_i h_i$ leaves the local objective unchanged and makes all edges nonnegative. The implementation recovers the switching signs by traversal, fixing the sign of vertex zero to +1. It rejects inconsistent cycles. The cases differ in their other draws as well as their signs and magnitudes. They are not paired sensitivity tests of a single factor.

The verifier checks the actual binary coefficients, including the site windows and row bound. It uses integer square roots and rounds numerator amplitudes upward and denominator amplitudes downward. The column window classifies the 27 examples with row bound at most 0.162. The other nine test stronger coupling. A bound less than 3.125 proves positive definiteness by diagonal dominance after scaling.

## Iterates and global certification

Work in switched coordinates with nonnegative off-diagonals. Both solvers start at the common upper vector $BA$, with $B^2=\max_i (JA)_i/(d_iA_i)-1$, and with the exact scalar formula for the minimizing contrast evaluated in binary64. Ordinary DCA solves the two cubic equations per site for the tangent subproblem. Paired Newton eliminates the contrast by the scalar cubic inverse and solves its sparse reduced system via SciPy spsolve with SuperLU. Both run 24 updates for trace generation. Afterward we retain both trajectories through the first DCA crossing of the absolute objective gap $10^{-6}$. The target and certificate never enter the update rules.

Each compressed JSON file contains the signed graph and both trajectories in the original coordinates. The arrays pn and dca are indexed by update number from zero. Each entry holds the vectors [h,t]. The verifier uses an 80-bit dyadic grid and rejects inputs that cannot be represented exactly on it. It recomputes the signed switch independently, then uses nonnegative off-diagonals and positive oriented means. At the final shared Newton point it chooses $w_i=(Jh)_i/h_i$. The identity

$$
v^\top(\mathrm{diag}(w)-J)v
=\sum_{i<j}J_{ij} h_i h_j (v_i/h_i-v_j/h_j)^2\ge0
$$

gives a separable global lower bound $L$. The verifier isolates the two scalar cubic roots per site by integer bisection and rounds the lower bound outward. It evaluates every recorded objective with exact integer operations. The minimum objective $U$ of all archived candidates provides an upper bound. An update reaches the tolerance if $E-L\le10^{-6}$. Every earlier point must satisfy $E-U>10^{-6}$. Replay fails if these tests do not resolve the first crossing of the true objective gap. Exact evaluations concern the stored binary vectors, not symbolic iterations of a real-arithmetic solver. To reproduce the iterates themselves, rerun graphs.py.

## Results

| Maximum row sum, nominal | Cases | Newton updates | DCA updates | Positive matched updates with both strict inequalities |
|---|---:|---:|---:|---:|
| 0.05, 0.10 or 0.15 | 27 | 3 | 11–13 | 324 / 324 |
| 1.50 | 9 | 3–4 | 10–15 | 110 / 110 |

After initialization, every recorded Newton objective is strictly below the corresponding ordinary DCA objective, and every oriented Newton mean is strictly smaller than its counterpart in DCA. The maximum final Newton gap at the last shared update is less than $2.164\times10^{-21}$. This is separate from the first update meeting the target. For each of the 27 low-coupling cases, the first DCA crossing is at update 11, 12 or 13 for 64, 256 or 1024 sites, respectively. All first-crossing counts exclude initialization.

In graphs.csv, lower and upper use the final shared Newton state for the price bound and the feasible cost, respectively. The gap_upper field is their difference rounded up before decimal display. In trajectories.csv, the two gap columns use the certified lower bound. The objective and coordinate differences are rounded down from exact fractions. The coordinate test concerns switched means in their original units before normalization by $A_i$. Dividing both algorithms' means by the same positive $A_i$ preserves the inequalities.
