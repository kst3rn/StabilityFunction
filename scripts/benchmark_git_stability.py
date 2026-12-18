"""Run with sage -python scripts/benchmark_git_stability.py compare.

For a baseline, pass "single" with the baseline module on the import path.
Times in milliseconds are median[min,max] of five fresh curves, excluding
construction (Sage itself factors during construction). Each group has a
10-second wall limit in a separate process. Only cached columns prime the
curve's _decompose. The full and square columns both skip early smoothness.
"""
import sys
from statistics import median
from time import perf_counter
from multiprocessing import get_context
from sage.all import GF, QQ, PolynomialRing, prod, set_random_seed
from sage.libs.singular.function_factory import singular_function
from semistable_model.curves.plane_curves import ProjectivePlaneCurve as Curve


def corpus():
    set_random_seed(421)
    for K in (QQ, GF(2), GF(4, 'a'), GF(101)):
        R = PolynomialRing(K, 'x,y,z')
        x,y,z = R.gens()
        a = K.gen() if K != QQ else K(2)
        yield 'smooth', x**4+y**3*z+z**4+x*z**3
        yield 'project', x**4+x*y**2*z+x*y*z**2
        yield 'conic', x*y+z**2
        yield 'quad', (x*y+z**2)*(x**2+x*y+a*y**2)
        yield 'power', (x**4+y**3*z+z**4)**2
        yield 'nodes', x*y*z*(x+y+z)*(x*y+y*z+a*x*z)
        yield 'many', prod(x+i*y+i*i*z for i in range(12))
        yield 'sparse', x**17+y**17+z**17+a*x*y*z**15
        for d,b in [(7,5),(8 if K == QQ else 12,64)]:
            yield 'dense'+str(b), R({(i,j,d-i-j): K.random_element() if K != QQ
                else K(2**b+i**3+17*j+i*j*j) for i in range(d+1) for j in range(d-i+1)})


def blocks(f):
    fs, es = singular_function('sqrfree')(f)
    return [(g,e) for g,e in zip(fs,es) if g.degree() > 0]


def normalize(f):
    return f * (~f.lc())


def check(f, factors):
    assert normalize(prod(g**e for g,e in factors)) == normalize(f)
    expected = dict(normalize(f).factor())
    found = {}
    for g,e in factors:
        for h,n in g.factor():
            assert n == 1 and normalize(h) not in found
            found[normalize(h)] = e
    assert found == {normalize(h):e for h,e in expected.items()}


def trials(f, fn, cached=False):
    times = []
    for _ in range(5):
        X = Curve(f)
        if cached:
            X._decompose

        try:
            start = perf_counter()
            result = fn(X)
            times.append(1000*(perf_counter()-start))
        except Exception as exc:
            return type(exc).__name__
    return f'{median(times):.3f}[{min(times):.3f},{max(times):.3f}]' + (str(result) if isinstance(result,bool) else '')


def measure(*args):
    ctx = get_context("fork")
    reader, writer = ctx.Pipe(False)
    p = ctx.Process(target=lambda: writer.send(trials(*args)))
    p.start()
    p.join(10)
    if p.is_alive():
        p.kill()
        p.join()
        return "timeout"
    return reader.recv() if p.exitcode == 0 else "failed"


def square(X):
    X.__dict__['_decompose'] = blocks(X.defining_polynomial())
    return X._geometric_stability(True)


def run(mode):
    methods = {
        "full_only": lambda X: X._decompose,
        "blocks_only": lambda X: blocks(X.defining_polynomial()),
        "smooth_only": Curve.is_smooth,
        "full": lambda X: X._geometric_stability(True),
        "square": square,
        "unfiltered": lambda X: X._geometric_stability(False),
        "early": lambda X: X.degree() > 2 and (X.is_smooth() or X._geometric_stability(True)),
        "cached_full": lambda X: X._geometric_stability(True),
        "production": Curve.is_git_stable,
        "cached_production": Curve.is_git_stable,
    }
    if mode == "single":
        methods = {"production": Curve.is_git_stable}
    elif mode != "compare":
        raise ValueError("use compare or single")
    print("field case degree terms", *methods, flush=True)
    for name, f in corpus():
        if mode == "compare":
            check(f, blocks(f))
        timings = [measure(f, fn, label.startswith("cached"))
                   for label, fn in methods.items()]
        print(f.base_ring().order() if f.base_ring() != QQ else 'Q',
              name, f.degree(), len(f.dict()), *timings, flush=True)
        results = {t.split("]")[-1] for label,t in zip(methods,timings)
                   if label != "smooth_only" and t.endswith(("True", "False"))}
        assert len(results) <= 1, (name, f, timings)


if __name__ == '__main__':
    run(sys.argv[1])
