# Paired quartic networks

**English** · [Français](README.fr.md) · [Nederlands](README.nl.md) · [Tiếng Việt](README.vi.md)

This repository contains the code, data and certificates for *Directed sum-of-squares certificates and Newton comparisons for paired quartic networks*.

Kim Phuc Tran · [kim-phuc.tran@ensait.fr](mailto:kim-phuc.tran@ensait.fr)

1. Univ. Lille, ENSAIT, ULR 2461 – GEMTEX – Génie et Matériaux Textiles, F-59000 Lille, France
2. International Chair in Data Science and Explainable Artificial Intelligence, International Research Institute for Artificial Intelligence and Digital Transformation (IAD), Dong A University, Da Nang, Vietnam

## Results dashboard

[Open the offline dashboard](docs/results-dashboard.html) after cloning or downloading the repository. The report runs in a local browser without a server.

![Running results dashboard](docs/images/interface.webp)

The numerical timing view and the convexification view render the existing PDF figures without changing the source experiments. For exact reproduction of a previously distributed archive, use its original Git revision; the documentation hashes on this branch account for the preview additions.

[Convexification figure (PDF)](Fig1.pdf) · [Newton comparison (PDF)](Fig2.pdf)

## Reproducing the results

Use an unmodified extracted copy. The driver validates SHA-256 checksums and then works in a new temporary directory. The first command checks the archived certificates accessible with Python alone. The following two commands install the numerical dependencies and run the complete replay, including the native solvers. A recent Linux installation with make and a C++17 compiler is required for the native code. Run without Python optimization flags. The recorded environment used Python 3.12.16 and GCC 14.2.

~~~sh
python -B verify_all.py --stdlib
python -m pip install -r requirements.txt
python -B verify_all.py
~~~

Full replay rebuilds three shared libraries from source, checks 2,100 endpoints on 100 paths across three protocols and 225 additional endpoints in the coupling sweep, reproduces the summary statistics from original elapsed times, validates the other experiments, and regenerates the figures. To measure elapsed times on your computer, run make and python -B compare.py in each of warm, cold and hybrid on a separate copy. The local instructions describe additional regeneration commands that overwrite tables. Use an unmodified archive when running the checksum driver.

## Contents

| Folder or file | Evidence |
| --- | --- |
| gain | Exact coefficient tests over the full parameter interval in Appendix A, the three-vertex example in Section 3.3 and regression tests |
| envelope_demo | Contact equations, envelope Newton solver, 491-point sweep, two-sided rational enclosure of the strict gap |
| gram | Directed three-variable sum of squares, integer Gram matrices, exact verification and optional numerical regeneration |
| scale | Matched edges on connected networks of 10, 24 and 50 sites, local Gram SDPs, rational subdivision and timing records |
| warm | Shared starting point and external scalar stopping threshold, six methods, and a three-method coupling sweep in coupling.py |
| cold | Initialization and a common sufficient gap test inside each timed solve, six methods, no external threshold supplied |
| hybrid | Separate comparison of nine schedules on exactly the same paths |
| networks | Signed and unsigned grid, star and random networks, full stored trajectories through first DCA crossing |
| asymmetric | Unequal pairs, triples, quartets, mixed sizes, both initializations and a dynamic program for signs |
| bbtiny | Signed triangle and two-site gap, independent verification of spatial partitions with and without restricted price bounds |
| pilot | Low-rank control with different tasks and computational environments |
| verify_boundary.py | Rational counterexample to extending the trajectory order to exact-ray boosted DCA |
| figures.py | Vector figures for the manuscript |

Unless specified otherwise in a local note, floating-point coefficients in a certificate stand for the exact binary numbers saved in the file. The two-site example with edge 1/10 and the signed triangle use rational problem coefficients. Synthetic inputs and seeds are documented in the individual directories. No human subjects, personal records or industrial measurements were used.
