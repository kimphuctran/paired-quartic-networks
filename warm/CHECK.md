
## Coupling sweep

After make, run python -B coupling.py to reconstruct 225 endpoints from
coupling.csv and check their gaps with integer arithmetic. Run
python -B coupling.py --measure on a separate copy to measure new times.
All paths have a=d=1 and diagonal 13/4. For each length m and index k=0,...,4
draw the m fields with NumPy default_rng(910000+10*m+k) as uniform integers
464 through 512 divided by 256. The same fields are used at each of the
five coupling levels. Each off-diagonal is gamma/2 and the endpoints have
one neighbor. The algorithm and stopping target are the supplied-start
protocol of compare.py with 8192/m solves per timed batch. Source files are
shared with the six-method comparison. One warm-up precedes 18 batches.
The recorded run used one CPU in the process affinity mask on an Intel Xeon
Platinum 8573C. On Linux, taskset -c CPU can bind the job to a chosen core.
