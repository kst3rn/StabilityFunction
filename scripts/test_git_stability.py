"""Independent finite flag checks. Run with sage -python scripts/test_git_stability.py."""
from sage.all import GF, QQ, PolynomialRing, ProjectiveSpace, matrix, vector
from semistable_model.curves.plane_curves import ProjectivePlaneCurve as Curve


def witnesses(f):
    """Enumerate all flags and test the boundary rays of the weight subdivision."""
    K = f.base_ring()
    plane = list(ProjectiveSpace(2,K))
    d = f.degree()
    for P in plane:
        p = vector(K,list(P))
        for L in plane:
            l = vector(K,list(L))
            if p*l:
                continue
            u = next(v for v in matrix.identity(K,3).rows() if l*v)
            v = next(v for v in matrix(K,[l]).right_kernel().basis()
                     if v.cross_product(p))
            g = f(*(vector(f.parent().gens())*matrix([u,v,p])))
            rays = {(1,0),(0,1)}
            for i,j,k in g.exponents():
                if (3*i-d)*(d-3*k)<0:
                    rays.add((abs(d-3*k),abs(3*i-d)))
            for a,b in rays:
                if all((2*a+b)*i+(b-a)*j-(a+2*b)*k >= 0
                       for i,j,k in g.exponents()):
                    yield tuple(P), tuple(L), a,b,g


def reference():
    for q in (2,4,8):
        K = GF(q,'a')
        x,y,z = PolynomialRing(K,'x,y,z').gens()
        f = (x*y+z**2)*(x**2+x*y+y**2)
        flags = list(witnesses(f))
        assert bool(flags) == (q==4)
        assert not Curve(f).is_git_stable()
        if q == 4:
            assert len({P for P,*_ in flags}) == 2
            assert all(any(c**2 != c for c in P) for P,*_ in flags)
        for P,L,a,b,g in flags:
            m = min(i+j for i,j,k in g.exponents())
            r = min(i for i,j,k in g.exponents() if i+j==m)
            assert 3*r > 4
        print(q,len(flags))


def differential():
    from sage.all import set_random_seed
    set_random_seed(421)
    for q, count in [(4,40),(8,6)]:
        K = GF(q,'a')
        R = PolynomialRing(GF(2),'x,y,z')
        for n in range(count):
            d = 4+n%2
            f = R({(i,j,d-i-j):GF(2).random_element()
                   for i in range(d+1) for j in range(d-i+1)})
            flags = list(witnesses(f.change_ring(K)))
            if q == 4:
                # A heavy line in degrees 4 and 5 also has orbit size <= 2.
                assert Curve(f).is_git_stable() == (not flags), f
            elif flags:
                assert not Curve(f).is_git_stable(), f
            if any(not b for _,_,a,b,g in flags):
                continue
            assert len({P for P,*_ in flags}) <= 2
            for P,L,a,b,g in flags:
                assert all(c**4 == c for c in P)
                m = min(i+j for i,j,k in g.exponents())
                if 3*m < 2*d:
                    r = min(i for i,j,k in g.exponents() if i+j==m)
                    assert 3*r > d and 2*r > m
        print('checked', count, 'forms over GF',q)


def examples():
    from sage.all import QuadraticField, polygen
    from semistable_model.curves.plane_curves import _ordered_weight, _small_points
    assert _ordered_weight([(4,0,0)],4)
    assert not _ordered_weight([(0,2,1)],3)
    assert not _ordered_weight([(1,0,2)],3)
    assert _ordered_weight([(2,0,2),(1,2,1)],4)
    assert not _ordered_weight([(2,0,2),(0,3,1)],4)
    A = QuadraticField(2,'u')
    for K in (QQ,GF(2),GF(3),GF(4,'a'),GF(9,'a'),GF(5),A,A.extension(polygen(A)**2-3,'b')):
        R = PolynomialRing(K,'x,y,z')
        x,y,z = R.gens()
        a = K.gen() if K != QQ else K(2)
        conic = x*y+z**2
        cases = [(x,False),(conic,False),(x*y,False),(conic**3,False),
                 (y**2*z-x**3,False),(x*y*z,False),
                 (x*y*z+x**3+y**3,False),
                 (x**4+x*y**2*z+x*y*z**2,True),
                 ((x*y+z**2)**2*x*z,False),
                 (x**2*z**2+y**4+x**3*y,False)]
        if K.characteristic()!=3:
            cases.append((x**3+y**3+z**3,True))
        if K.characteristic()!=2:
            cases += [((x**2+y**2+z**2)*(x**2+y**2),False),
                      ((x*y+z**2)*(x**2+y**2),True)]
        else:
            cases.append((conic*(x**2+x*y+y**2),False))
        for f,expected in cases:
            for g in (f,a*f(y+z,z,x+a*y),f**2):
                assert Curve(g).is_git_stable() == expected, (K,g,expected)
        print('examples', K)
    x,y,z = PolynomialRing(QQ,'x,y,z').gens()
    # Norm for alpha^3 = 2.
    triangle = x**3+2*y**3+4*z**3-6*x*y*z
    assert not Curve(triangle).is_git_stable()
    assert not Curve(triangle**2).is_git_stable()
    assert len(list(_small_points([x**2,(y**2-z**2)**2],2))) == 2
    assert len(list(_small_points([x**2,(y**2+z**2)**2],2))) == 1
    assert Curve((x**4+y**3*z+z**4)**2).is_git_stable()
    # A heavy smooth conic with four transverse intersections.
    assert Curve((x*y+z**2)**3*(x**2+y**2)).is_git_stable()
    assert not Curve(x**2*(x**4+y**4+z**4)).is_git_stable()
    # Multiplicity 4 at (0:0:1) in degree 6 without a repeated line.
    assert not Curve((x**4+y**4)*z**2+x**6+y**6).is_git_stable()
    # The two zero-weight monomials after adjoining I.
    E = QuadraticField(-1, 'I')
    i = E.gen()
    x,y,z = PolynomialRing(E,'x,y,z').gens()
    f = (x**2+y**2+z**2)*(x**2+y**2)
    assert f((x+z)/2,(x-z)/(2*i),y) == (x*z+y**2)*x*z
    assert not Curve(f).is_git_stable()

    # A parameter named u used to collide with the elimination coordinate.
    # Over GF(4) the quadratic needs GF(16), not GF(2^2).
    for K in (A,GF(4,'a')):
        x,y,z = PolynomialRing(K,'x,y,z').gens()
        c = K.gen() if K.is_finite() else K.gen()+3
        h = x**2+x*y+c*y**2
        f = h*(h+z**2)
        assert not Curve(f).is_git_stable()
        assert not Curve(f(z,x,y)).is_git_stable()
        assert not Curve(f(x+c*y,y,z+x)).is_git_stable()
        if K.is_finite():
            assert not list(witnesses(f))

    x,y,z = PolynomialRing(GF(3),'x,y,z').gens()
    assert Curve((x**4+y**4+z**4)**3).is_git_stable()


def tangent_and_blocks():
    from benchmark_git_stability import check, blocks
    for K in (GF(2), GF(3), GF(4,'a'), GF(9,'a')):
        x,y,z = PolynomialRing(K,'x,y,z').gens()
        a = K.gen()
        p = K.characteristic()
        f = a*((x+a*y)**2*(y+z)**3*(x*y+z**2))**p
        assert not any(f.gradient())
        check(f, blocks(f))
        X = Curve(f)
        for L in (x,y,x+a*y):
            M = y if L == x else x
            for r in range(1,7):
                cone = L**r*M**(r-1)
                tangent = X._dominant_tangent(cone, [x,y,z])
                assert tangent and L.divides(tangent)
                assert X._dominant_tangent(cone*M, [x,y,z]) is None


if __name__ == '__main__':
    tangent_and_blocks()
    examples()
    reference()
    differential()
