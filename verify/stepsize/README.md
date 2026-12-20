# Replay for Part II: the proximal-parameter endpoint at unit relaxation

Section and equation numbers below refer to the merged paper `paper/drparams.tex`, whose Sections 11–22 form Part II. Run from the directory containing this file. Use Python 3.10 or newer and a POSIX shell. The verifier needs only the standard library and no network connection.

~~~sh
sh verify.sh quick
sh verify.sh full
~~~

Both commands start by checking the SHA-256 manifest. Both run the complete proof calculation with Python optimization enabled. A successful run ends with `PASS: quick` or `PASS: full`. Any failed check or incorrect command line returns a nonzero exit status. To select a specific interpreter, set `PYTHON` to its executable path.

Full mode also runs ordinary Python, the consistency checks and the rejection suite. It needs write access here for temporary copies, which are removed automatically. The original certificates are never modified. Without a POSIX shell, run the following in this directory to perform the arithmetic and tests directly. These commands omit the manifest check.

~~~sh
python3 -B -O verify.py
python3 -B verify.py
python3 -B -O crosscheck.py
python3 -B -O test_controls.py
~~~

## Data and tests

| File | Contents | Check |
| --- | --- | --- |
| example.json | Decimal strings for the five-dimensional example | witness.py checks 84 ordered supports and the squared gap using rational arithmetic. |
| uniform.json | Six initial pairs and three polynomial coefficient pairs | uniform.py verifies signs, value cancellation, two free coordinates, polynomial degrees and positive definiteness. |
| center.json | 152 integers with denominator 10^80 | endpoint.py checks the inverse residual, contraction, reciprocal projection, signs and three matrix margins. |
| brackets.json | 17 pairs of lower and upper tests | brackets.py checks a positive dual certificate and a strict reduced violation for each horizon. |
| bounds.txt | Ceilings of the calculated factors in Sections 16 and 17 | enclosure.py rebuilds the centred polynomials. The verifier compares all 107 lines after checking the exact bounds. |

The first four lines of bounds.txt give the factors in equation (36), in order. Divide these ceilings by 10^35, 10^70, 10^35 and 1, respectively, to get the four displayed bounds. Every remaining line gives a variation factor multiplying 10^(-35). Weight and slack labels use zero-based row numbers from Section 15. Slope labels use zero-based Gram indices 6 through 11 and the zero slope. Gram and dual refer to the two specific principal blocks. No factor is taken from this transcript to establish an inequality.

The common forms.py implements packing, interpolation and exact elimination. The optional argument to verify.py names a directory containing the four JSON files and bounds.txt, useful for testing changes to the data. The normal entry point verify.sh checks the distributed files.

The additional crosscheck.py exercises the finite identities in Sections 13–18 and 21. If paper/drparams.tex is present two levels up, it checks the printed numerical data against the certificates. The proof arithmetic works with this verifier directory alone. The rejection tests run deliberately false inputs and require specific failure reasons, including nonzero exits under optimized Python.

These calculations verify the proof data. They do not require the numerical search that proposed them. See the paper for the reduction, existence, lifting and all-horizon arguments, and CHECKS.md in the archive for the test map.
