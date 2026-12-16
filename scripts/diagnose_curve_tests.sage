"""Standalone probes for pre-existing examples. Run from repository root via load."""
from semistable_model.curves.plane_curves_valued import PlaneCurveOverValuedField
from semistable_model.curves.cusp_resolution import resolve_cusp
from semistable_model.curves.plane_curves import ProjectivePlaneCurve

# Recover the expected polynomial from the unmodified module example.
import semistable_model.curves.cusp_resolution as cusp_module
R.<a> = QQ[]
expected = R(next(line.split('defining polynomial ')[1] for line in
                  cusp_module.__doc__.splitlines() if 'defining polynomial ' in line))
S.<z,x,y> = QQ[]
F = 2*z^4 + 2*x*y*z^2 - x^3*z + y^2*z^2 + x^4 + y^4
vL, thickness, tail, index = resolve_cusp(F, QQ.valuation(2))
actual = R(vL.domain().defining_polynomial().list())
print('Cusp field polynomial', actual)
for h in (expected, actual):
    places = QQ.valuation(2).mac_lane_approximants(h)
    assert [(w.E(), w.F()) for w in places] == [(8, 1)]
K.<u> = NumberField(expected)
v = QQ.valuation(2).extension(K)
print('Hensel valuations', v(actual(u)), v(actual.derivative()(u)))
assert v(actual(u)) > 2*v(actual.derivative()(u))

# Check the two partial flags from the flags() example directly.
X = ProjectivePlaneCurve((x-y)^2*z)
flags = list(X.flags())
assert len(flags) == 2 and (x-y)^2 in [f.line^2 for f in flags if f.line is not None]
assert any(f.point == [0,1,1] for f in flags)
assert X.multiplicity([0,1,1]) == 3

# Exercise the current API without replacing anything in the regression script.
load('scripts/test_tame_assumption.sage')
set_random_seed(421)
F = random_smooth_quartic()
X = PlaneCurveOverValuedField(F, QQ.valuation(5))
M = X.git_semistable_model()
Y = M.special_fiber()
v = M.base_ring_valuation()
ramification = ZZ(1/v(v.uniformizer()))
print('Seeded trial', F, Y.is_git_stable(), ramification, ZZ(5).divides(ramification))
