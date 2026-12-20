"""Exact checks for the large-step Douglas–Rachford proof. Python standard library."""
from pathlib import Path
from fractions import Fraction
import sys
import json
from forms import require
import brackets
import endpoint
import uniform
import witness

ROOT=Path(__file__).resolve().parent

def unique(items):
    result={}
    for key,value in items:
        require(key not in result,'duplicate key')
        result[key]=value
    return result

def load(root,name):
    obj=json.loads((root/(name+'.json')).read_text(encoding='utf-8'),object_pairs_hook=unique)
    def validate(x):
        if isinstance(x,list):
            for v in x:validate(v)
        elif name=='brackets' and isinstance(x,dict):
            for v in x.values():validate(v)
        else: require(type(x)==(str if name=='example' else int),'data type')
    validate(obj)
    return obj

def decimal(n,d):
    u,v=divmod(n,10**d)
    return str(u)+'.'+str(v).zfill(d)

def main(root):
    examples=load(root,'example')
    gap,mins=witness.check(examples)
    require(gap>Fraction(64,10**12) and mins[0]>Fraction(93,10**12) and
            mins[1]>Fraction(2,10**12),'example margins')
    print('Rational R^5 example at 2.83839, 84 oriented inequalities positive. Gap',gap)
    uniform.check(load(root,'uniform'))
    print('Six prefixes and all six-update blocks at t=71/25 passed.')
    limits = endpoint.check(load(root,'center'), (root/'bounds.txt').read_text(encoding='ascii'))
    print('Recomputed endpoint bounds, ceilings of exact factors')
    for name in ('Phi','remainder','Jacobian','Hessian','G+S','Gram','dual'):
        v = limits[name]
        print(' ', name, -(-v.numerator // v.denominator))
    for prefix in ('weight-', 'slack-', 'slope-'):
        terms = [v for key,v in limits.items() if key.startswith(prefix)]
        print(' ', prefix[:-1], len(terms), 'tested, maximum ceiling',
              max(-(-v.numerator // v.denominator) for v in terms))
    print('Contraction, ranks and signs passed. N=6 interval',
          decimal(endpoint.LOW,30),decimal(endpoint.HIGH,30))
    bounds=load(root,'brackets')
    horizons=[n for n in range(3,21) if n!=6]
    require(set(bounds)==set(map(str,horizons)),'horizon coverage')
    for n in horizons:
        data=bounds[str(n)]
        brackets.check(n,data)
        require(data[1]-data[0]==10 and brackets.SCALE==10**8,'interval width')
        print('N=%2d'%n,decimal(data[0],8),decimal(data[1],8))
    print('PASS: all exact arithmetic checks')

if __name__=='__main__':
    try:
        require(len(sys.argv)<=2,'usage: verify.py [certificate_directory]')
        main(Path(sys.argv[1]) if len(sys.argv)==2 else ROOT)
    except Exception as exc:
        print('FAIL:',type(exc).__name__,str(exc),file=sys.stderr)
        sys.exit(1)
