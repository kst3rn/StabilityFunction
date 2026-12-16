"""Full factorial and Hasse strategy experiment. Run with sage -python."""
import csv
import random
import sys
from time import perf_counter_ns

from sage.all import GF, QQ, PolynomialRing, set_random_seed
from benchmark_instability import Curve, corpus, validate
from instability_variants import Experiment

DEGREES = (8, 10, 15, 20, 30)
OPTIONS = {'R': [], '-': [], 'L': ['local'], 'I': ['interval'],
           'LI': ['local', 'interval'], 'H': ['hasse'], 'LH': ['local', 'hasse'],
           'IH': ['interval', 'hasse'], 'LIH': ['local', 'interval', 'hasse'],
           'LI2': ['local', 'interval', 'second'],
           'LIA': ['local', 'interval', 'adaptive']}


def larger():
    for field, k in [('Q', QQ), ('2', GF(2)), ('3', GF(3)),
                     ('4', GF(4, 'a')), ('9', GF(9, 'a'))]:
        x, y, z = PolynomialRing(k, 'x,y,z').gens()
        a = k(3) if k == QQ else k.gen()
        for d in DEGREES:
            yield field, 'radial', x**d + a*y**(d-1)*z
            yield field, 'triple', x**d + y**d + a*y**3*z**(d-3)
            yield field, 'power', (x*y + a*z**2)**(d//2)*x**(d%2)


def run(inputs, options, repeats):
    rng = random.Random(971)
    writer = csv.writer(sys.stdout, lineterminator='\n')
    writer.writerow('field case degree repeat variant cache ns witness'.split())
    expected = {}
    for field, label, f in inputs:
        key = field, label.removesuffix('-random'), f.degree()
        print(field, label, f.degree(), file=sys.stderr, flush=True)
        for rep in range(repeats):
            names = list(options)
            rng.shuffle(names)
            if rep == 0:
                names.remove('R')
                names.insert(0, 'R')
            for name in names:
                X = Curve(f) if name == 'R' else Experiment(f, options[name])
                for cache in ('cold', 'warm'):
                    start = perf_counter_ns()
                    flag = X.instability()
                    elapsed = perf_counter_ns() - start
                    validate(f, flag)
                    result = int(flag is not None)
                    assert expected.setdefault(key, result) == result, (key, name, flag)
                    writer.writerow([field, label, f.degree(), rep, name, cache, elapsed, result])
        sys.stdout.flush()


if __name__ == '__main__':
    set_random_seed(421)
    run({'small': corpus, 'large': larger}[sys.argv[1]](), OPTIONS, 3)
