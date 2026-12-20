# Internal review and response

This release merges two internally reviewed manuscripts, one on the relaxation endpoint and one on the proximal-parameter endpoint, into a single paper. Before merging, both were reviewed from five independent perspectives (an editor's reading for significance and fit, methodology, domain literature, practical and cross-disciplinary relevance, and a devil's-advocate reading aimed at the core claims), each theorem was checked in an adversarial review by a separate language model, and the main results were re-tested with independently written code. No reviewer found an error in either proof. The substantive findings and their handling are below.

## Correctness checks

| Finding or test | Outcome |
| --- | --- |
| Attempt to break Theorem 1: recompute the one-update identity, the endpoint polynomial and the 3-D violation independently | Identity residual zero, `Res_s(P, G) = 256 F`, `F` irreducible, rational example with both planes active and relative gap `9.75 × 10⁻¹²`. No discrepancy. |
| Attempt to break Theorem 2: recompute the 5-D example independently; reproduce `θ_N` with an independent performance-estimation program | All 84 ordered inequalities strict, relative gap `1.98 × 10⁻²¹`; thresholds for `N = 3, 5, 6, 7` reproduced to solver accuracy. No discrepancy. |
| Adversarial model review, Theorem 1 | Correct; verifier replayed; no issues. |
| Adversarial model review, Theorem 2 | Correct; two minor points (launcher needed a temporary file; two preprint descriptions came from summaries). Both fixed. |
| Derivation of Part I identities relies on SymPy | The one-update identity is now re-derived independently (`verify/independent/`); the remaining dependence is stated in Appendix A and `CHECKS.md`. |
| Paper-to-data linkage | Both verifiers now read the merged paper and check the printed digests, endpoints, block inputs, enclosure table and example entries. |

## Presentation and scope

| Finding | Response |
| --- | --- |
| Two separate papers obscure the common question | Merged into one paper about a single object, the safe region of `(γ/β, λ)`, with Corollary 3 stating exactly what is proved about it and Figure 1 separating proved facts from numerics. |
| Significance and practical meaning not explained | New Section 1.3: iteration counts, monotonicity of step lengths, what `θ*` does and does not recommend, the ADMM caveat, and that failure of the bound is not divergence. |
| Theorem 1 could be read as a threshold for each fixed `γ ≤ β` | Restated as a statement about the whole class `γ ≤ β`, with the counterexample at `γ = β`; the abstract, introduction and claims table say so, and Section 23.1 shows numerically that the threshold rises for `γ < β`. |
| Violations need dimension three and five | Stated in the theorems, abstract and open questions. |
| Size of the failure beyond the thresholds not reported | New Section 23.2 and Table 5 (numerical): roughly quadratic growth, below `10⁻³` over `λ ≤ 1.40` at `θ = 1` and `θ ≤ 2.9` at `λ = 1`. |
| No minimal polynomial for `θ*` | Computed `θ*` to about 1980 digits and ran an LLL search to degree 80: no relation of small height exists (Section 23.3). The degree remains open and is listed as an open question. |
| Earlier numerical estimate `1.3969` conflicts with `λ* = 1.39664` | Explained in Sections 1 and 1.4: the violation just above `λ*` is below the solver tolerance used earlier. |
| Notation collisions between the two manuscripts | Unified: `θ = γ/β`, `σ = 1/θ` in Part II, `μ` for Part II multipliers, `φ` for Part II values, `ζ_k` and `ξ` in Part I; notation table added. |
| Thin and partly outdated bibliography | Expanded and checked: journal version of Wang et al. (with arXiv numbering noted), Davis–Yin, Giselsson–Boyd, Ryu–Taylor–Bergeling–Giselsson, Zamani–Abbaszadehpeivasti–de Klerk, Güler, Gu–Yang, Kim, Lieder, Park–Ryu, Rump, Themelis–Patrinos. |
| Interpolation lemma not attributed | Attributed to Taylor, Hendrickx and Glineur before Lemma 5. |
| Joint region not studied | New Section 23 maps the region numerically for `N ≤ 10`: the deciding horizon moves from 2 to 7 as `θ` grows; open questions list what would be needed to prove the whole boundary. |
| Stationarity corollary of the earlier release | Stated as not extended here. |

## Remaining limits

The whole boundary of the safe region, the threshold for a fixed `γ < β`, the minimal polynomial of `θ*`, and whether the failure beyond the thresholds is uniformly small are open. The work is AI-assisted, internally checked, not peer reviewed and not formalized in a proof assistant.
