"""Cross-check every nonempty cubic support against PPL over QQ."""
from sage.all import QQ, PolynomialRing
from instability_variants import feasible, pc

R = PolynomialRing(QQ, 'x,y,z')
x, y, z = R.gens()
flag = pc.ProjectiveFlag(QQ, [0, 0, 1], x)
assert flag.base_change_matrix().is_one()
terms = R.monomials_of_degree(3)
for mask in range(1, 1 << len(terms)):
    f = sum(t for i, t in enumerate(terms) if (mask >> i) & 1)
    assert feasible(f) == flag.is_unstable(pc.ProjectivePlaneCurve(f)), f
print(mask, 'supports passed')
