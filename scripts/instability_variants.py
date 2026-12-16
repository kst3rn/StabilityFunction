"""Experimental variants for QQ and finite fields. Production code stays intact."""
from functools import cached_property
from math import comb

from sage.libs.singular.function_factory import singular_function
from semistable_model.curves import plane_curves as pc

sqrfree = singular_function('sqrfree')


def blocks(f):
    factors, powers = sqrfree(f)
    return [(g, int(e)) for g, e in zip(factors, powers) if g.degree() > 0]


def hasse(f, r, start=1):
    # Include mixed partials in each requested order.
    terms = f.dict()
    for n in range(start, r+1):
        for i in range(n+1):
            for j in range(n-i+1):
                h = n-i-j
                data = {(a-i,b-j,c-h): v*comb(a,i)*comb(b,j)*comb(c,h)
                        for (a,b,c), v in terms.items() if a>=i and b>=j and c>=h}
                g = f.parent()(data)
                if g:
                    yield g


def feasible(g):
    # Normalize the first strict inequality A*u+B*v>0 to A^2+B^2
    # by writing (u,v)=(A,B)+t*(-B,A), w=-u-v.
    support = iter(g.dict())
    i,j,k = next(support)
    A,B = int(i-k),int(j-k)
    if not (A or B):
        return False
    ln, ld, un, ud = -1, 0, 1, 0  # infinite endpoints
    for i,j,k in support:
        a,b = int(i-k),int(j-k)
        c,s = a*A+b*B, b*A-a*B
        if s > 0:
            if -c*ld > ln*s:
                ln,ld = -c,s
        elif s < 0:
            if c*ud < un*(-s):
                un,ud = c,-s
        elif c <= 0:
            return False
        if ld and ud and ln*ud >= un*ld:
            return False
    return True


def expansion(f, p):
    x = f.parent().gens()
    j = max(i for i in range(3) if p[i])
    u,v = [i for i in range(3) if i != j]
    a,b = p[u]/p[j],p[v]/p[j]
    args = list(x)
    args[j],args[u],args[v] = f.parent().one(), x[u]+a, x[v]+b
    parts = f(*args).homogeneous_components()
    m = min(parts)
    args[j],args[u],args[v] = x[j], x[u]-a*x[j], x[v]-b*x[j]
    return m, parts[m], args


class Experiment(pc.ProjectivePlaneCurve):
    def __init__(self, f, options):
        super().__init__(f)
        self.options = options

    @cached_property
    def components(self):
        if 'square' not in self.options:
            return self._decompose
        result = []
        for g,e in blocks(self.defining_polynomial()):
            if 3*e > self.degree() and g.degree() > 1:
                result.extend((h,e*n) for h,n in g.factor())
            else:
                result.append((g,e))
        return result

    @cached_property
    def candidates(self):
        f = self.defining_polynomial()
        reduced = f.parent().one()
        for g,e in self.components:
            reduced *= g
        Y = pc.ProjectivePlaneCurve(reduced)
        r = int(self.degree())//3
        if r < 2 or not {'hasse', 'second', 'adaptive'}.intersection(self.options):
            return Y.singular_points()
        eqs = [reduced, *reduced.gradient()]
        if 'adaptive' in self.options:
            for n in range(2, r + 1):
                eqs.extend(hasse(f, n, start=n))
                # The homogeneous ideal has only the cone vertex left.
                if n < r and f.parent().ideal(eqs).dimension() <= 0:
                    return []
        elif 'second' in self.options:
            eqs.extend(hasse(f, 2, start=2))
        else:
            eqs.extend(hasse(f, r))
        return self.projective_plane.subscheme(eqs).rational_points()

    def instability(self):
        d = self.degree()
        k = self.base_ring()
        f = self.defining_polynomial()
        for g,e in self.components:
            if g.degree() == 1 and 3*e > d:
                return pc.ProjectiveFlag(k,None,g)
        for p in self.candidates:
            if 'local' in self.options:
                m,cone,args = expansion(f,p)
            else:
                m = self.multiplicity(p)
            if 3*m > 2*d:
                return pc.ProjectiveFlag(k,p,None)
            if 3*m <= d:
                continue
            if 'local' in self.options:
                # A block of multiplicity > m/2 necessarily has degree one.
                lines = [(g(*args),e) for g,e in blocks(cone) if 2*e > m]
            else:
                lines = pc.PPC_TangentCone(self,p).embedded_lines()
            for line,e in lines:
                if 2*e <= m:
                    continue
                flag = pc.ProjectiveFlag(k,p,line)
                if 'interval' in self.options:
                    if feasible(pc._apply_matrix(flag.base_change_matrix(),f)):
                        return flag
                elif flag.is_unstable(self):
                    return flag
        return None
