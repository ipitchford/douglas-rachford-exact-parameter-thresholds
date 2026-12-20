# Verification record · 20 December 2026

**Scope.** Theorems 1 and 2 and Corollary 3 of *Exact relaxation and stepsize thresholds for the sharp Douglas–Rachford residual bound* (`paper/drparams.tex`). The smooth proximal map comes first, the fixed set is nonempty, and all statements hold in every real Hilbert space. Theorem 1 concerns the uniform class `0 < γ ≤ β`; the counterexample uses `γ = β`, so the threshold for a fixed smaller `γ` is outside the claim. Theorem 2 concerns `λ = 1` and every `γ > 0`. The rest of the safe region is described only numerically (Section 23). Section numbers below refer to the merged paper: Part I is Sections 2–10 and Appendix A, Part II is Sections 11–22.

## Part I (Theorem 1): review map

| Item | Argument and location | Inspectable evidence |
| --- | --- | --- |
| Scaling and nesting | §2 maps both functions in both directions, preserves trajectories and fixed sets, and includes `D = 0`. | Analytic. |
| Interpolation | §2 proves the smooth inequality by descent and the nonsmooth one by the subgradient inequality. | `derive.local` pairing checks; the soft-threshold attainment example in §2. |
| Endpoint | §3: exact rational brackets, monotonicity, the resultant `256F`, irreducibility of `F` by reduction modulo 11. | `certificates/root.json`: bracket evaluations, Sylvester matrix and determinant, Frobenius residues and a Bézout witness. |
| One update | §4: multiplier matrices `J, K`, the remainder Gram matrix, its diagonal factorization and the last coefficient vanishing exactly at `λ*`. | `certificates/two.json`; independently re-derived by `verify/independent/check_two_step_sym.py`. |
| Violations above `λ*` | §5: Taylor expansion at the endpoint, strict positivity, a three-dimensional realization with both planes active. | `certificates/witness.json`; `verify/relaxation/rational_example.py` and the independent `verify/independent/check_rational3d.py` (λ = 1.396642, exact fractions). |
| Potential and transfers | §§6–7: the one-update potential, all function values cancelled, transfer tables in both directions. | `certificates/local.json`, `derive.local`, `derive.short`. |
| Starting blocks | §8: two terminal and two continuing blocks, polynomial matrices interpolated at three nodes. | `certificates/blocks.json` with positive rational pivots of every control matrix. |
| Tail | §9: one certificate for every subsequent pair, concavity, ten scaled determinant lists. | `certificates/tail.json`; degree-bounded identity checks at eleven integer points. |
| Base range | §10: the range through unit relaxation with the modified potential and four parameter boxes (reproducing the earlier release for completeness). | `certificates/base.json`, all transformed coefficient lists. |

## Part II (Theorem 2): review map

| Item | Argument and location | Inspectable evidence |
| --- | --- | --- |
| Reduction both ways | §§12–14, Lemma 5 (interpolation, after Taylor–Hendrickx–Glineur) and Proposition 6 (lifting strictly feasible reduced data with a large parameter `M`). | `forms.py` builds the rows; `crosscheck.py` compares unreduced slacks and objectives on 18 signed examples. |
| Endpoint system | §15: 152 polynomial equations at `N = 6`; §16 exact bounds on the isolating box, ceilings `131, 477, 953, 953` in equation (36). | `center.json`, `bounds.txt`; `enclosure.py` rebuilds the centred polynomials; `endpoint.py` checks the self-map and contraction. |
| Signs and ranks | §17: 49 weights, 30 unselected slacks, 21 squared distances; ranks 4 and 8 from the two positive blocks. | Separate centre and variation rejection tests for every scalar. |
| Violations above `θ*` | §18 (every real `θ > θ*`), §19 (a rational example at 2.83839 in `R^5`). | `example.json`, `witness.py`; independently `verify/independent/check_example5d.py` (exact fractions, 42 ordered pairs per list, relative gap `1.98 × 10⁻²¹`). |
| All other horizons | Table 3 (enclosures of `θ_N`, `N ≤ 20`), §§20–21 (six starts, a repeatable six-update block, Bernstein test in `11/k` for `N ≥ 11`). | `brackets.json` (17 horizons), `uniform.json`, `uniform.py`. |
| Paper binding | §22 prints the digests; the verifier checks the two 30-digit endpoints (they occur exactly once), Table 3, the active rows and 77 example entries in `paper/drparams.tex`. | `crosscheck.py` `test_paper`. |

## Independent checks made for this release

* `check_two_step_sym.py` re-derives the one-update sum-of-squares identity from the definitions in §4 with SymPy, checks the sign conditions on the parameter range, recomputes `λ*`, the resultant ratio `256` and irreducibility of `F` (112.9 s).
* `check_rational3d.py` and `check_example5d.py` recompute both rational counterexamples from scratch in exact arithmetic (under 0.1 s each).
* An independent reduced performance-estimation program written from the text (`verify/numerics/redpep.py`), generalized to arbitrary relaxation, reproduces the one-update threshold in `[1.3966, 1.3967]` at `θ = 1` and the six-step threshold in `(2.838, 2.8388)` at `λ = 1`, and the enclosures of `θ_3, θ_5, θ_7`.
* Two adversarial reviews by a separate language model, one per theorem, each replayed the verifiers and found no correctness issue. Two minor points were acted on: the Part II launcher no longer needs a temporary file for its manifest check, and the descriptions of two recent preprints are limited to what their abstracts state.

## Numerical evidence (not proof)

`verify/numerics/` contains the per-horizon thresholds (`refine_joint.*`, 25 values of `θ`, `N = 2..10`, 874 s), the confirmation and excess runs with a second formulation (`postcheck.*`), and the figure and table generator (`makefig.py`). Acceptance rule: a threshold is kept only if the second formulation gives `B_N − 1 < 10⁻⁵` at `λ_N − 0.01` and `B_N − 1 > max(2 × 10⁻⁵, 3 × (value below))` at `λ_N + 0.01`. Solver noise is about `10⁻⁵`, so horizons `N ≥ 8` with `θ ≤ 3` are mostly rejected; the deciding horizon there is not affected. `minpoly/` holds `θ*` to about 1980 digits (four Newton steps with the exact evaluator of `verify/stepsize/endpoint.py`, residual below `10⁻¹⁹⁹⁹`) and an LLL search over degrees 2–60, 64, 72, 80: every shortest vector has height within two orders of magnitude of the generic value, so no integer relation of small height exists. This bounds, but does not determine, the degree of `θ*`.

## Recorded runs

macOS, CPython 3.14.7 (SymPy 1.14.0, mpmath 1.3.0 for Part I), one thread.

| Command | Outcome | Wall time |
| --- | --- | ---: |
| `./verify/relaxation/verify.sh full` | All seven certificates, paper digests, block inputs and minor lists; 14 negative controls rejected | 10.2 s |
| `(cd verify/stepsize && sh verify.sh full)` | Manifest of 17 files; all exact checks; paper data matched; 234 internal rejections and 22 nonzero exits | 24.4 s |
| `python3 -B verify/independent/check_two_step_sym.py` | Identity residual zero; `λ*`; `Res/F = 256`; `F` irreducible | 112.9 s |
| `python3 -B verify/independent/check_example5d.py verify/stepsize/example.json` | PASS | 0.06 s |
| `python3 -B verify/independent/check_rational3d.py` | PASS | 0.03 s |

## Limits

The verifiers certify the arithmetic of the certificates and their agreement with the printed data; the reductions from the analytic statements to those finite checks are in the text and require mathematical reading. The Part I derivation of the defining identities relies on SymPy; its one-update identity was re-derived independently, the block and tail identities were not. Nothing here has been formalized in a proof assistant or peer reviewed.

## Reference scope

The baseline was checked against the 17 December 2026 release (Theorems on `λ ≤ 11/10`, the counterexamples from `2797/2000`, and its numerical observations). The proximal-point comparison uses Wang, Ma, Yang and Zhou, arXiv:2410.08890 version 1 (Lemma 2.3(i), Remark 3.1), published in INFORMS Journal on Optimization 8(2), 2026. Journal metadata for the other cited articles were checked against Crossref. The descriptions of Liu and Hu (arXiv:2612.01305) and Santamaria (arXiv:2611.29137) are limited to their abstracts. None of these references is needed to certify the theorems.
