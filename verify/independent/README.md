# Independent checks

Short programs written separately from the two verifiers, from the definitions in the paper. Each `.out` file is the recorded output (with wall time).

| Program | Checks | Needs |
| --- | --- | --- |
| `check_two_step_sym.py` | Re-derives the one-update identity of Section 4 (residual numerator zero), the sign conditions of `J` and `K` on a grid of the parameter range, `λ*`, `Res_s(P, G)/F = 256` and irreducibility of `F` | SymPy 1.14.0, mpmath 1.3.0 |
| `check_rational3d.py` | The three-dimensional example at `λ = 1.396642` above `λ*`: both planes active at the first evaluation, all three at the second, positive squared gap, in exact fractions | standard library |
| `check_example5d.py ../stepsize/example.json` | The five-dimensional example of Section 19: strict interpolation of both lists (42 ordered pairs each, including the star) and strict violation at `N = 6`, in exact fractions | standard library |

The grid sign checks in the first program are a sanity check; the proof of the signs is the exact certificate in `verify/relaxation/certificates/two.json`.
