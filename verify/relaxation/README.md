# Exact replay for Part I: the relaxation endpoint

Use the complete release directory. The checker reads `paper/drparams.tex` (Part I and Appendix A) as well as the seven JSON files and `verify/relaxation/SHA256SUMS`. Section numbers below refer to the merged paper, whose Sections 2–10 form Part I. The PDF is provided for reading. No network access, optimizer or TeX installation is needed for replay.

## Run

The recorded environment is CPython 3.14.7 with SymPy 1.14.0 and mpmath 1.3.0. The two packages are pinned in `requirements.txt`. To use an existing environment, set `PYTHON` to the absolute path of its interpreter. From the release root run

```sh
./verify/relaxation/verify.sh quick
./verify/relaxation/verify.sh full
```

If installing the packages is necessary, these commands create a dedicated environment from a local Python 3.14 installation. Package installation needs an index or a configured local package cache.

```sh
python3.14 -m venv .venv
.venv/bin/python -m pip install -r verify/relaxation/requirements.txt
PYTHON="$PWD/.venv/bin/python" ./verify/relaxation/verify.sh full
```

The launcher uses `-B -O` and single-threaded BLAS settings. Every failure exits nonzero. A successful run ends with `PASS quick` or `PASS full` followed by the elapsed time. The two modes read the same files and both check the complete positive proof data. The full mode also requires rejection of 14 specific changes. It modifies only in-memory copies. Neither mode writes certificates.

To generate another copy, choose an unused directory. The launcher changes to `verify/relaxation/` before resolving paths, so supply an absolute output path.

```sh
./verify/relaxation/verify.sh emit "$PWD/rebuilt"
diff -r verify/relaxation/certificates rebuilt/certificates
cmp verify/relaxation/SHA256SUMS rebuilt/SHA256SUMS
```

The emit command refuses an existing destination. It reconstructs the certificates from formulas and runs the rational checks on the serialized data. It does not read the distributed certificates. For a standalone checksum pass, use `(cd verify/relaxation && shasum -a 256 -c SHA256SUMS)`. The separate manifest at the release root covers the entire distribution except itself.

## What the programs do

* `derive.py` constructs the polynomial, matrix and sign data from the mathematical definitions. It compares the Sylvester determinant with elimination, reconstructs the two-evaluation remainder from both lists, builds the witness Gram representation, tests its activity identities and verifies the local and terminal identities. It constructs each starting block directly from the state recursion and oriented slacks. In those loops the index −1 is the star and nonnegative indices start at zero. The exported indices start at one with a literal star. It checks elimination pivots, exact pair determinants, the two-square identity and all base-domain transforms.
* `replay.py` reads parsed data using standard-library fractions and modular arithmetic. It multiplies out the interval transforms separately, checks the root evaluations, Frobenius chain and Bézout relation, adds the local coefficient tables, recovers the block pivots by unit lower triangular factorization, checks the quadratic interpolants and transforms the original base polynomials again. For each tail matrix the entries have degree at most two, so a leading determinant has degree at most ten. Comparison with the supplied polynomials at eleven distinct integer arguments proves polynomial equality. Their signs on the full ray follow from the coefficients.
* `verify.py` checks the manifest, invokes both computations, and requires byte equality with a fresh derivation for every file. It parses the printed starting coefficients and scaled tail determinants and checks the digest lines in Appendix A. It does not parse general mathematical prose. The control run changes seven defining formulas separately, then changes one record in each JSON file and recomputes the corresponding manifest. Each expected diagnostic is checked.
* `crosscheck.py` runs in full mode. It recovers starting and tail matrices by polarizing the remainder changes in §§6–9, using three nodes in the relevant variable for each quadratic matrix polynomial. It also compares the twelve multiplier formulas in §4 and the five Taylor coefficients in §5 to the stored data.
* `rational_example.py` can also be run alone with `python3 -B -O verify/relaxation/rational_example.py`. It computes the two proximal steps of the Section 5 example (Part I), verifies that both planes tie at each point with the required signs, and tests absolute and relative gaps using fractions.

## Data conventions

The files use ASCII JSON with a final newline. All rational quantities are integers or reduced fraction strings. Arrays of univariate coefficients have constant term first. Pairs of such arrays encode rational functions. In a sign record, `factors` is a human-readable pair using `**` for powers, and `transformed_n` and `transformed_d` are coefficient lists after clearing the two interval substitutions separately. The denominator test is strict. The field `strict` applies to the numerator. These strings are never executed.

| File | Exact contents |
| --- | --- |
| root.json | P, F, parameter map, brackets with evaluations, derivative signs, Sylvester matrix and determinant, reduction modulo 11 with residues and Bézout coefficients |
| two.json | J and K with weights and signs, remainder Gram matrix, three rows and diagonal of its factorization, residual two-by-two block and determinant |
| witness.json | Parameter signs, endpoint identity, Taylor coefficients 0 to 4 and the four strict tests |
| local.json | Sparse coefficient table in the listed outer variables, each coefficient a sparse polynomial in k, L and omega |
| blocks.json | One record per block with weights, polynomial matrix and the three control matrices and pivots |
| tail.json | Matrices in k and all leading determinants in k−5 at both endpoints |
| base.json | Two original sparse polynomials and four substitutions for each with degrees, full transformed terms and simultaneous face coefficients |

In a block record the coordinates `b1` through `bm` are increments of the smooth slopes. The columns of a weight row are list, i, j, polynomial in L, value at 1, value at 7/5. In a base box the two bounds describe the relaxation and the auxiliary variable. A missing upper end denotes a ray and a missing pair denotes the absent axis. The third axis always runs from zero to infinity. Each sparse monomial ends with its coefficient. Missing powers are zero.

## Rebuilding the paper

Use a TeX installation with latexmk, pdfLaTeX, BibTeX and the packages in the preamble. Run `(cd paper && latexmk -pdf -halt-on-error -interaction=nonstopmode drparams.tex)` in a working copy. Build timestamps and tool versions may change the PDF digest. The certificate digests apply to the exact JSON bytes. See `CHECKS.md` for scope, recorded runs and limitations.
