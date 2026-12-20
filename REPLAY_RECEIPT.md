# Release replay

One replay of the frozen candidate bytes (before the DOI was added), from a fresh extraction, 20 December 2026, on macOS
(Apple silicon) with one thread and uv 0.10.4 (Homebrew 2026-02-17). Only release metadata changed afterwards: the version and DOI line of
`paper/drparams.tex` and `paper/drparams.pdf`, one paragraph of `README.md`, a release line at the end of `AI_INDEX.md`,
`SHA256SUMS`, and the new files `CITATION.cff`, `.zenodo.json`, `ENVIRONMENT.txt`, `RESEARCH_GATES.json`,
`REPLAY_RECEIPT.md` and `.github/workflows/verify.yml`. After the DOI line was added, Part I (full) and Part II (quick) were
run again on the release copy and passed, so the printed digests, endpoints and tables still match the certificates.

## Programs

Each was run from the top folder with the command in `README.md` or `REPLAY.txt`.

| Command | Interpreter | Exit | Result | Seconds |
|---|---|---|---|---|
| `./verify/relaxation/verify.sh full` | CPython 3.14.7 optimize 0 sympy 1.14.0 mpmath 1.3.0 | 0 | all seven certificates, exact derivation, paper digests, block inputs and minor lists; 14 internal rejections | 10 |
| `sh verify/stepsize/verify.sh full` | CPython 3.14.7 | 0 | manifest of 17 files, all exact checks, paper data matched; 234 internal rejections and 22 expected nonzero exits | 43 |
| `verify/independent/check_two_step_sym.py` | CPython 3.14.7 optimize 0 sympy 1.14.0 mpmath 1.3.0 | 0 | output equal to the recorded `.out` file except the timing lines | 104 |
| `verify/independent/check_example5d.py verify/stepsize/example.json` | CPython 3.14.7 | 0 | output equal to the recorded `.out` file except the timing lines | under 5 |
| `verify/independent/check_rational3d.py` | CPython 3.14.7 | 0 | output equal to the recorded `.out` file except the timing lines | under 1 |
| `verify/numerics/makefig.py ../../paper` (on a separate copy, from the stored `postcheck.json`) | CPython 3.12.11 matplotlib 3.9.2 numpy 2.2.6 | 0 | `paper/tab_map.tex` byte-identical; `fig_region.pdf` regenerated (not byte-identical to the shipped file, which was drawn in another environment) | 5 |
| `latexmk -pdf -halt-on-error` of `paper/drparams.tex` (separate copy) | pdfTeX 3.141592653-2.6-1.40.29 (TeX Live 2026) | 0 | 35 pages; text identical to the shipped PDF; no overfull or underfull boxes, no undefined references | 5 |

`SHA256SUMS` verified before the run; afterwards every file of the extraction was unchanged. The 15-minute numerical
refinement (`refine_joint.py`, `postcheck.py`) is evidence only and was not rerun. Seconds are wall-clock and are not part
of any compared output.

## Negative controls

- One digit of the lower end of the 30-digit interval for `θ*` printed in Theorem 2 altered: Part II stops ("printed endpoint").
- One hex digit of the digest of `certificates/two.json` printed in the paper altered: Part I stops ("paper digest two.json").
- Altering the lower end of the printed interval for `λ*` downwards (which widens it, so the statement stays true) is not
  detected by Part I; the interval is certified in `certificates/root.json`, and an exact standard-library check confirmed
  that the printed interval brackets a sign change of `F`.

## Continuous integration

GitHub Actions (`.github/workflows/verify.yml`, ubuntu-24.04) runs both verifiers in full and the independent checks, and compares the output of each independent check with its recorded .out file after removing the three timing lines (real, user, sys) written by /usr/bin/time; all other lines must match exactly.
