"""QQ decomposition costs, and matched end-to-end runs with a heavy line."""
import csv
import random
import sys
from time import perf_counter_ns

from sage.all import QQ, PolynomialRing, prod, set_random_seed
from instability_grid import DEGREES, Experiment, run

R = PolynomialRing(QQ, 'x,y,z')
x, y, z = R.gens()


def forms():
    rng = random.Random(731)

    def dense(n, bits):
        return R({(i, j, n-i-j): rng.randrange(2**(bits-1), 2**bits)
                  for i in range(n+1) for j in range(n+1-i)})

    for d in DEGREES:
        for bits in (8, 128, 512):
            yield bits, 'dense', dense(d, bits)
            yield bits, 'product', dense(d//2, bits)*dense(d-d//2, bits)
            e = d//3+1
            yield bits, 'line', (x+y+z)**e*dense(d-e, bits)


def normalize(f):
    return f * (~f.lc())


def measure():
    out = csv.writer(sys.stdout, lineterminator='\n')
    out.writerow('degree bits actual_bits family repeat method ns'.split())
    for bits, family, f in forms():
        actual = max(int(c).bit_length() for c in f.coefficients())
        print(f.degree(), bits, family, file=sys.stderr, flush=True)
        for rep in range(4):
            results = {}
            for name in ('full', 'square')[::(-1)**rep]:
                X = Experiment(f, [name])
                start = perf_counter_ns()
                parts = X.components
                elapsed = perf_counter_ns()-start
                assert normalize(prod(g**e for g, e in parts)) == normalize(f)
                results[name] = (normalize(prod(g for g, e in parts)),
                                 {(normalize(g), e) for g, e in parts
                                  if g.degree() == 1 and 3*e > f.degree()})
                out.writerow([f.degree(), bits, actual, family, rep, name, elapsed])
            assert results['full'] == results['square']
        sys.stdout.flush()


def pencils():
    for d in DEGREES:
        for bits in (8, 128, 512):
            yield 'Q', 'pencil'+str(bits), prod(x + (2**(bits-1)+i)*y for i in range(d))


if __name__ == '__main__':
    set_random_seed(421)
    if sys.argv[1] == 'parts':
        measure()
    elif sys.argv[1] == 'pencil':
        run(pencils(), {'R': [], 'S': ['square']}, 4)
    else:
        run((('Q', 'line'+str(bits), f) for bits, family, f in forms() if family == 'line'),
            {'R': [], 'S': ['square']}, 4)
