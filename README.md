# Exact relaxation and stepsize thresholds for the sharp Douglas–Rachford residual bound

Anonymous · 20 December 2026 · text and data CC0 1.0, original code MIT (see `LICENSE`)

Version 0.1.0-candidate. DOI [10.5281/zenodo.25459947](https://doi.org/10.5281/zenodo.25459947) (all versions: [10.5281/zenodo.25459946](https://doi.org/10.5281/zenodo.25459946)). Repository https://github.com/ipitchford/douglas-rachford-exact-parameter-thresholds. Page https://evidencepress.org/releases/douglas-rachford-exact-parameter-thresholds/

Douglas–Rachford splitting for `f + r`, with `f` convex and `1/β`-smooth and `r` closed convex, is run with a proximal parameter `γ` and a relaxation `λ`. For the proximal point method (`f = 0`) the residual after `N − 1` updates satisfies the sharp bound `(1 + (N − 1)λ) ‖d_N‖ ≤ dist(w_1, Fix)` for `λ ≤ √2`. This release asks for which `(θ, λ)`, `θ = γ/β`, the same bound holds with a smooth term, for every instance and every horizon, and proves two exact boundary points of that safe region.

* **Theorem 1 (computer-assisted).** The bound holds for all data with `γ ≤ β` and all `N` exactly when `λ ≤ λ* ≈ 1.3966414523`, the root of a degree-nine integer polynomial. Above `λ*` it fails after a single update in `R^3` with `γ = β`. All runs with two or more updates are safe through `7/5`.
* **Theorem 2 (computer-assisted).** At `λ = 1` the bound holds for all `N` exactly when `θ ≤ θ* ≈ 2.8383882048` (enclosed to 30 digits). Above `θ*` it fails at `N = 6` in `R^5`. Every other horizon is safe through `71/25`.
* **Numerical only.** A performance-estimation map of the region between these points, the excess beyond the thresholds, and an integer-relation search for `θ*`.

This release extends the 17 December 2026 release *Douglas–Rachford splitting with a smooth term* ([doi:10.5281/zenodo.25345548](https://doi.org/10.5281/zenodo.25345548)), which proved the bound for `λ ≤ 11/10` and left the interval up to `2797/2000` open. That release is unchanged.

## Contents

| Path | What it is |
| --- | --- |
| `paper/drparams.tex`, `paper/drparams.pdf` | The paper (35 pages), with `fig_region.pdf`, `tab_map.tex` and `latexmkrc` |
| `verify/relaxation/` | Exact verifier for Part I (Theorem 1): seven certificates, SymPy derivation and standard-library replay |
| `verify/stepsize/` | Exact verifier for Part II (Theorem 2): four certificates and a bounds transcript, standard library only |
| `verify/independent/` | Three short independent checks of the counterexamples and the one-update identity, with recorded output |
| `verify/numerics/` | The numerical map, excess table, figure generator and the high-precision digits and LLL search for `θ*` |
| `CHECKS.md` | What each check covers and does not cover |
| `REVIEW.md` | Findings of the internal review and how each was handled |
| `REPLAY.txt` | Commands and recorded output |
| `AI_INDEX.md` | Machine-oriented index of claims and evidence |
| `SHA256SUMS` | Manifest of every file in this release except itself |

## Replay

```sh
./verify/relaxation/verify.sh full        # needs Python 3.14 with sympy==1.14.0, mpmath==1.3.0; about 10 s
(cd verify/stepsize && sh verify.sh full) # Python 3.10+ standard library; about 25 s
```

Both verifiers read `paper/drparams.tex` and check the printed digests and tables against the certificates. Set `PYTHON` to choose an interpreter. The Part II verifier labels the ratio `θ` as `t` in its output.

## Status

AI-assisted research. Internally checked by exact replay of every certificate, independent re-derivation of the one-update identity, independent exact checks of both rational counterexamples, an independent performance-estimation reimplementation that reproduces both thresholds, and adversarial review by a separate language model. Not peer reviewed. Not formalized in a proof assistant. No priority claim is made.
