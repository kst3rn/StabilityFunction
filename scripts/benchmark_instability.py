"""Run from repository root with sage -python scripts/benchmark_instability.py."""
import csv
import inspect
import random
import sys
import textwrap
from collections import Counter
from contextlib import contextmanager
from time import perf_counter_ns

from sage.all import GF, QQ, PolynomialRing, matrix, vector, set_random_seed
from semistable_model.curves import plane_curves as pc

Curve = pc.ProjectivePlaneCurve
Flag = pc.ProjectiveFlag
Cone = pc.PPC_TangentCone


def corpus():
    rng = random.Random(421)
    for name, k in [('Q', QQ), ('2', GF(2)), ('3', GF(3)), ('4', GF(4, 'a')), ('9', GF(9, 'a'))]:
        R = PolynomialRing(k, 'x,y,z')
        x, y, z = R.gens()
        a = k.gen() if k != QQ else k(2)
        cases = dict(cusp=y**2*z-x**3, boundary=x*y*z,
                     equality=y**2*z**2+x**4+x*y**3,
                     high=x*y*z*(x+y+z)*(x*y+y*z+a*x*z)*(x**3+y**3+z**3),
                     heavy=(x+a*y+z)**4*(x*y+z**2),
                     repeated=(x*y+z**2)**2*x*z,
                     point=x**5+a*y**5, tangent=y**4*z**2+x**6+x**5*y,
                     nodes=x*y*z*(x+y+z)*(x*y+y*z+a*x*z),
                     generic=x**7+y**7+z**7+a*x**2*y**2*z**3,
                     conic=x**2+a*y*z, split=x*y)
        for label, f in cases.items():
            yield name, label, f
            while True:
                T = matrix(k, 3, [rng.randrange(-3,4)+a*rng.randrange(2) for _ in range(9)])
                if T.is_invertible():
                    break
            yield name, label+'-random', f(*(T*vector(R.gens())))


@contextmanager
def profile():
    """Instrument the actual methods temporarily, separating adjacent stages."""
    totals = Counter()
    saved = []
    def wrap(stage, fn):
        def measured(*args):
            start = perf_counter_ns()
            try:
                return fn(*args)
            finally:
                totals[stage] += perf_counter_ns()-start
        return measured

    def replace(cls, name, fn):
        saved.append((cls, name, getattr(cls, name)))
        setattr(cls, name, fn)

    # Split the two mixed methods at the factor and PPL calls.
    for cls, name, old, new in [
        (Cone, 'embedded_lines', 'tangent_cone_polynomial.factor()', 'factor_cone(tangent_cone_polynomial)'),
        (Flag, 'is_unstable', 'MILP = MixedIntegerLinearProgram',
         'return solve(G)\n\ndef solve(G):\n  MILP = MixedIntegerLinearProgram')]:
        src = textwrap.dedent(inspect.getsource(getattr(cls, name)))
        assert old in src
        ns = dict(vars(pc), factor_cone=wrap('cone_factor', lambda f: f.factor()))
        exec(src.replace(old, new), ns)
        if name == 'is_unstable':
            ns['solve'] = wrap('lp', ns['solve'])
        replace(cls, name, ns[name])
    for cls, name, stage in [(Curve,'singular_points','singular'), (Curve,'multiplicity','mult'),
                             (Cone,'__init__','cone'), (Cone,'embedded_polynomial','cone'),
                             (Flag,'base_change_matrix','transform')]:
        replace(cls, name, wrap(stage, getattr(cls, name)))
    # Matrix substitutions inside the cone belong to cone construction.
    Flag.is_unstable.__globals__['_apply_matrix'] = wrap('transform', pc._apply_matrix)
    from functools import cached_property
    prop = cached_property(wrap('factor', Curve._decompose.func))
    prop.__set_name__(Curve, '_decompose')
    replace(Curve, '_decompose', prop)
    try:
        yield totals
    finally:
        for cls, name, fn in reversed(saved):
            setattr(cls, name, fn)


def baseline():
    out = csv.writer(sys.stdout, lineterminator="\n")
    stages = 'factor singular mult cone cone_factor transform lp'.split()
    out.writerow(['field','case','cache',*stages])
    with profile() as totals:
        for field, label, f in corpus():
            X = Curve(f)
            for cache in ['cold','warm']:
                totals.clear()
                flag = X.instability()
                validate(f, flag)
                out.writerow([field,label,cache,*(totals[s] for s in stages)])


def validate(f, flag):
    if flag is None:
        return
    k = f.base_ring()
    x = f.parent().gens()
    p, line = flag.point, flag.line
    if line is None:
        assert p and any(p) and not f(*p)
        # Translate in homogeneous coordinates and read the highest radial power.
        j = next(i for i in range(3) if p[i])
        g = f(*(p[i]*x[j] + (0 if i == j else x[i]) for i in range(3)))
        assert 3*g.degree(x[j]) < f.degree()
        return
    assert line.degree() == 1 and line.is_homogeneous()
    if p is None:
        n = 0
        while not f % line:
            f = f // line
            n += 1
        assert 3*n > f.degree()+n
        return
    assert any(p) and not line(*p) and not f(*p)
    row = matrix(k, [[line[t] for t in x]])
    outside = next(v for v in (k**3).basis() if row*v)
    inside = next(v for v in row.right_kernel().basis() if matrix(k,[v,p]).rank()==2)
    T = matrix(k,[outside,inside,p])
    assert T.is_invertible()
    g = f(*(vector(x)*T))
    # Enumerate ordered balanced integral weights from the two extreme rays.
    support = list(g.dict())
    for total in range(1, 6*int(f.degree())+3):
        for a in range(total+1):
            b = total-a
            if all(a*(2*i-j-h)+b*(i+j-2*h)>0 for i,j,h in support):
                return
    raise AssertionError((f,flag))


def bench(names, repeats):
    from instability_variants import Experiment
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(['field','case','repeat','variant','cache','ns','witness'])
    failures = 0
    for field,label,f in corpus():
        expected = None
        for rep in range(repeats):
            for name in names[rep%len(names):]+names[:rep%len(names)]:
                X = Curve(f) if name=='ref' else Experiment(f,name.split('+'))
                for cache in ['cold','warm']:
                    try:
                        start = perf_counter_ns()
                        flag = X.instability()
                        elapsed = perf_counter_ns()-start
                        validate(f,flag)
                        if expected is None:
                            expected = flag is not None
                        assert expected == (flag is not None), (expected,flag)
                        out.writerow([field,label,rep,name,cache,elapsed,int(flag is not None)])
                    except Exception as exc:
                        print(field,label,name,cache,repr(exc),file=sys.stderr)
                        failures += 1
                        break
    assert not failures, failures


if __name__ == '__main__':
    set_random_seed(421)
    if len(sys.argv)==1:
        baseline()
    else:
        bench(['ref',*sys.argv[2:]],int(sys.argv[1]))
