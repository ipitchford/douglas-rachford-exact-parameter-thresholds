"""Deliberately false data. No success is inferred from an unexpected error."""
from copy import deepcopy
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
import json
import sys

from forms import require, basis
import endpoint as ep
import enclosure
import uniform
import crosscheck

ROOT = Path(__file__).resolve().parent


def file_controls():
    count = 0
    with TemporaryDirectory(dir=ROOT) as scratch:
        root = Path(scratch)
        for name in ('example.json','center.json','brackets.json','uniform.json','bounds.txt'):
            (root/name).write_bytes((ROOT/name).read_bytes())

        def reject(name, data, why):
            nonlocal count
            path = root/name
            original = path.read_bytes()
            path.write_text(data, encoding='ascii')
            try:
                result = run([sys.executable, '-B', '-E', '-s', '-O', str(ROOT/'verify.py'), str(root)],
                             capture_output=True, text=True)
                require(result.returncode == 1 and result.stderr.startswith('FAIL: ValueError '+why),
                        f'unexpected response to {name} {why}: {result.stderr}')
            finally:
                path.write_bytes(original)
            count += 1
            print('rejected', name, why, flush=True)

        def change(name, indices, value, why):
            data = json.loads((root/(name+'.json')).read_bytes())
            p = data
            for i in indices[:-1]:
                p = p[i]
            if value is None:
                del p[indices[-1]]
            else:
                p[indices[-1]] = value
            reject(name+'.json', json.dumps(data), why)

        change('example', [0,4], '180001', 'example violation')
        change('example', [3,1], '-1', 'example interpolation')
        change('example', [4,5], '-1', 'example interpolation')
        change('example', [4,5], '0.000000000003', 'example margins')
        change('uniform', [0,0,0,0,1], 1, 'edge sign')
        change('uniform', [0,0,0,0,0], 0, 'row sums')
        change('uniform', [1,1,1,2,2], 0, 'row sums')
        change('uniform', [0,5], None, 'block count')
        for mode in ('column sums', 'free coordinates', 'prefix 10 pivot'):
            data = json.loads((root/'uniform.json').read_bytes())
            M = data[0][0][0 if mode == 'prefix 10 pivot' else 1]
            if mode == 'prefix 10 pivot':
                # A zero-sum second difference also preserves the linear moment.
                for i, a in enumerate((1,-2,1)):
                    for j, b in enumerate((1,-2,1)):
                        M[i+6][j+6] -= a*b*1696339869302
            else:
                M[0][0] += 1
                M[0][1] -= 1
                if mode == 'free coordinates':
                    M[1][0] -= 1
                    M[1][1] += 1
            reject('uniform.json', json.dumps(data), mode)
        change('center', [-1], 0, 'root residual')
        change('center', [0], False, 'data type')
        record = (root/'bounds.txt').read_text(encoding='ascii')
        # A smaller Lipschitz constant would easily pass the contraction test.
        # Only an exact recomputation can detect this understated transcript.
        reject('bounds.txt', record.replace('Jacobian 953\n', 'Jacobian 1\n'), 'bound transcript')
        change('brackets', ['20'], None, 'horizon coverage')
        change('brackets', ['3',2,0], -1, 'dimensions or multipliers')
        change('brackets', ['3',3], 1, 'axial cancellation')
        change('brackets', ['3',4,-1], -10**35, 'upper slack')
        change('brackets', ['3',0], 634784790, 'lower residual pivot')
        # e.e is absent from the interpolation slacks.
        change('brackets', ['3',4,0], -1, 'upper Gram pivot')
        change('brackets', ['3',4,0], 10**35, 'upper violation')
        change('brackets', ['3',0], 284000000, 'bracket')
    print('PASS:', count, 'expected nonzero exits in optimized Python')


def internal_controls():
    count = 0
    def reject(message, function, *args):
        nonlocal count
        try:
            function(*args)
        except ValueError as error:
            require(str(error).startswith(message), f'expected {message}, got {error}')
            count += 1
            return
        raise RuntimeError('accepted '+message)

    point = json.loads((ROOT/'center.json').read_bytes())
    bounds, scalars, matrices, estimates = ep.enclosure_data(point)
    ep.transport(bounds, scalars, matrices, estimates)
    # Break each individual comparison while keeping the other data valid.
    for tag, why in [('Phi','Phi range'), ('remainder','self map'),
                     ('Jacobian','Jacobian contraction'), ('Hessian','Hessian contraction')]:
        reject(why, ep.transport, {**bounds,tag:10**100}, scalars, matrices, estimates)
    for tag in scalars:
        reject(tag+' center', ep.transport, bounds, {**scalars,tag:0}, matrices, estimates)
        reject(tag+' transport', ep.transport, {**bounds,tag:10**100}, scalars, matrices, estimates)
    for tag in matrices:
        broken = deepcopy(matrices)
        broken[tag][0][0][0] = 0
        reject(tag+' pivot', ep.transport, bounds, scalars, broken, estimates)
        reject(tag+' transport', ep.transport, {**bounds,tag:10**100}, scalars, matrices, estimates)
    reject('center displacement', ep.transport, bounds, scalars, matrices, (ep.RHO,1,0))
    reject('critical interval', ep.interval, point[-1]+10**60)
    reject('critical interval', ep.interval, 0)
    reject('tail comparison', ep.tail_comparison, 70, 71, 25)
    reject('row inventory', enclosure.expand, point, ep.K, ep.ALL, (0,)*49)
    reject('degree above three', enclosure.Poly({(1,1,2,3):1}).norms, 1)
    reject('point range', ep.enclosure_data, point[:-1])
    at = ep.system(point)
    D, C = ep.inverse(at[1])
    reject('inverse norm', ep.inverse_tests, *at[:2], 1, C)
    C[0] = [0]*152
    reject('inverse residual', ep.inverse_tests, *at[:2], D, C)
    expanded = enclosure.expand(point, ep.K, ep.ALL, ep.ACTIVE)
    for key, why in [((), 'polynomial values'), ((0,), 'polynomial derivative')]:
        p = expanded[0][0]
        p[key] = p.get(key, 0)+1
        reject(why, enclosure.compare, expanded, at, ep.K)
        p[key] -= 1
    # Synthetic tail matrices with one scalar pencil in the scaled block.
    # 2 f/k^2 in the code has the same sign as f/k^2.
    for target, (p, q, u) in enumerate([(-1,44,-242),(1,-44,484),(1,0,-242)]):
        tables = []
        for k in (0,1,-1):
            M = basis(13)
            for i in range(1,13):
                M[i][i] = k*k
            M[1][1] = p*k*k+q*k+u
            tables.append(M)
        reject(f'tail {target} pivot', uniform.bernstein, tables)
    tables[1][0][0] += 1
    reject('tail degree', uniform.bernstein, tables)
    crosscheck.test_tail_index()
    reject('tail index', crosscheck.test_tail_index, 1)
    crosscheck.test_size_choice()
    reject('lift size', crosscheck.test_size_choice, True)
    crosscheck.test_lift()
    reject('lift objective', crosscheck.test_lift, 'objective')
    reject('lift slacks', crosscheck.test_lift, 'row')
    reject('dropped values', crosscheck.test_lift, 'drop')
    crosscheck.test_gains()
    for tag in ('smooth','convex','star','last'):
        reject(tag+' gain', crosscheck.test_gains, tag)
    print('PASS:', count, 'targeted internal rejections, including every sign and transport test')


if __name__ == '__main__':
    internal_controls()
    file_controls()
