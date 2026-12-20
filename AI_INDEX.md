# AI index: exact parameter thresholds for the sharp Douglas–Rachford residual bound

Machine-oriented map of the claims in this release and the files that support each one. Author: Anonymous. Date: 20 December 2026. Text and data CC0 1.0; original code MIT ([LICENSE](LICENSE)).

## Object of study

Douglas–Rachford splitting with the smooth proximal step first, `x_i = prox_{γf}(w_i)`, `y_i = prox_{γr}(2x_i − w_i)`, `d_i = x_i − y_i`, `w_{i+1} = w_i − λ d_i`, where `f` is convex with `1/β`-Lipschitz gradient and `r` is closed convex. The bound under study is `(1 + (N − 1)λ)² ‖d_N‖² ≤ dist(w_1, Fix)²`, the sharp proximal-point bound. The safe region `S` is the set of `(θ, λ)`, `θ = γ/β`, for which it holds for all instances and all `N`.

## Claims, status and evidence

| Claim | Status | Evidence |
| --- | --- | --- |
| For all data with `γ ≤ β`, the bound holds for all `N` iff `λ ≤ λ*`, where `λ*` ∈ (1.3966414523312319, 1.3966414523312320) is the root of `5L⁹+5L⁸−38L⁷+10L⁶+49L⁵−103L⁴+336L³−232L²−144L+16`, of degree nine | Proved, computer-assisted (Theorem 1) | [paper](paper/drparams.tex) Part I; [verifier](verify/relaxation/verify.py); [certificates](verify/relaxation/certificates/) |
| Violation for every `λ > λ*` at `N = 2` in `R³` with `γ = β` | Proved | [paper](paper/drparams.tex) §5; [rational example](verify/relaxation/rational_example.py); [independent check](verify/independent/check_rational3d.py) |
| With `γ ≤ β`, all `N ≥ 3` are safe through `λ = 7/5` | Proved, computer-assisted | §§6–10; [blocks](verify/relaxation/certificates/blocks.json), [tail](verify/relaxation/certificates/tail.json), [base](verify/relaxation/certificates/base.json) |
| At `λ = 1`, the bound holds for all `N` iff `θ ≤ θ*`, `θ*` ∈ (2.838388204771799191305150785606, 2.838388204771799191305150785607), algebraic | Proved, computer-assisted (Theorem 2) | Part II; [verifier](verify/stepsize/verify.py); [endpoint](verify/stepsize/endpoint.py); [centre](verify/stepsize/center.json); [bounds](verify/stepsize/bounds.txt) |
| `θ_6 = θ*`; `θ_N ≥ 71/25` for `N ≠ 6`; enclosures of `θ_N` for `N ≤ 20` | Proved, computer-assisted | Table 3; [brackets](verify/stepsize/brackets.json); [uniform certificate](verify/stepsize/uniform.json) |
| Violation for every `θ > θ*` at `N = 6` in `R⁵`; rational example at `θ = 2.83839` | Proved | §§18–19; [example](verify/stepsize/example.json); [independent check](verify/independent/check_example5d.py) |
| `S` is nested in `θ`, contains `(0,1] × (0, λ*]` and `{(θ, 1): θ ≤ θ*}`, and lies in `λ ≤ √2` | Proved (Corollary 3) | §1.1 |
| Along the boundary of `S` the deciding horizon moves from `N = 2` (θ ≤ 1.5) through 3, 4, 5 to `N = 6` near `θ*`, and to 7 near `θ = 3` | Numerical, `N ≤ 10` | §23.1, Table 4, Figure 1; [thresholds](verify/numerics/postcheck.json); [program](verify/numerics/redpep.py) |
| Worst-case excess beyond the thresholds is roughly quadratic and below `10⁻³` over `λ ≤ 1.40` (θ = 1) and `θ ≤ 2.9` (λ = 1) | Numerical | §23.2, Table 5; [second formulation](verify/numerics/fullpep.py) |
| No integer polynomial of degree ≤ 80 and small height vanishes at `θ*` | Numerical | §23.3; [digits](verify/numerics/minpoly/tstar_digits.json); [LLL results](verify/numerics/minpoly/lll_result.json) |

## Relation to earlier work

Extends the Evidence Press release of 17 December 2026, doi:10.5281/zenodo.25345548, which proved the bound for `γ ≤ β`, `λ ≤ 11/10` and gave violations from `λ = 2797/2000`. New here: the exact endpoint `λ*` with matching violations, the range `7/5` for `N ≥ 3`, the entire `θ` direction including `θ*`, and the numerical map. The proximal-point case `f = 0` is due to Wang, Ma, Yang and Zhou (INFORMS J. Optim. 8(2), 2026).

## How to check

* Part I: `./verify/relaxation/verify.sh full` (Python 3.14, SymPy 1.14.0, mpmath 1.3.0), about 10 s. See [README](verify/relaxation/README.md).
* Part II: `cd verify/stepsize && sh verify.sh full` (Python 3.10+, standard library), about 25 s. See [README](verify/stepsize/README.md).
* Independent checks and numerics: [verify/independent](verify/independent/) and [verify/numerics](verify/numerics/README.md).
* Scope and recorded runs: [CHECKS.md](CHECKS.md); review findings: [REVIEW.md](REVIEW.md); commands and outputs: [REPLAY.txt](REPLAY.txt).

## Assurance

AI-assisted. Internally checked by exact certificate replay, independent recomputation and adversarial review by a separate language model. Not peer reviewed. Not formalized in a proof assistant. No priority claim is made.

Release: version 0.1.0-candidate, DOI 10.5281/zenodo.25459947 (concept DOI 10.5281/zenodo.25459946), repository https://github.com/ipitchford/douglas-rachford-exact-parameter-thresholds. Release records: [RESEARCH_GATES.json](RESEARCH_GATES.json) (prior-art and limitation records), [REPLAY_RECEIPT.md](REPLAY_RECEIPT.md) (release replay), [ENVIRONMENT.txt](ENVIRONMENT.txt), [CITATION.cff](CITATION.cff).
