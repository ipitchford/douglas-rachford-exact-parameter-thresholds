# Numerical exploration (evidence, not proof)

Nothing in this folder is used in the proofs of Theorems 1 and 2. It supports Section 23 of the paper and Figure 1.

| File | Purpose |
| --- | --- |
| `redpep.py` | Reduced performance-estimation problem written from Section 13, generalized to relaxation `λ` (coefficients `1 + (N − i)λ` and `(N − i)λ`). A negative optimal value means the reduced data violate the bound. |
| `fullpep.py` | Second formulation: all interpolation rows, `d_N` as an explicit Gram coordinate, normalization `c_N² ‖d_N‖² = 1`; the value is `1/B_N`. |
| `scan_joint.py`, `scan_joint.*` | Coarse grid scan (18 values of `θ`, `λ` from 0.1 to 1.6 in steps of 0.05, `N = 2..10`). Exploratory. |
| `refine_joint.py`, `refine_joint.*` | Per-horizon thresholds: first `λ` on a 0.025 grid with reduced value below `−2 × 10⁻⁵`, then eight bisection steps (874 s). |
| `postcheck.py`, `postcheck.*` | Confirms each threshold with `fullpep.py` at `λ_N ± 0.01` and computes the excess table. |
| `makefig.py` | Applies the acceptance rule of Section 23 and writes `paper/tab_map.tex` and `paper/fig_region.pdf`. |
| `minpoly/refine.py` | Newton refinement of the Part II endpoint system with the exact evaluator of `verify/stepsize/endpoint.py` (run as `python refine.py ../../stepsize 2000`). Writes `tstar_digits.json`; the field `t_star` is `θ*`. |
| `minpoly/lll.py`, `lll_result.json` | LLL integer-relation search for `θ*`, degrees 2–60, 64, 72, 80. Every shortest-vector height is within two orders of magnitude of the generic value. |

Environment used: CPython 3.12 with NumPy, CVXPY 1.6.0 and Clarabel (performance estimation, double precision); Matplotlib 3.9.2 (figure); python-flint 0.9.0 and mpmath 1.3.0 (digits and LLL). Solver noise is of order `10⁻⁵`; see Section 23 for the acceptance rule and for which entries were rejected.
