r"""
Projective plane curves
=======================

The class :class:`ProjectivePlaneCurve` represents a curve in
`\mathbf{P}^2` defined by a homogeneous polynomial in three variables
over a field. The curve may be reducible or nonreduced.

Methods are provided to compute irreducible components, singular points
and tangent cones, and to test stability and semistability in the sense
of geometric invariant theory (GIT).
"""

# ****************************************************************************
#       Copyright (C) 2025 Kletus Stern <sternwork@gmx.de>
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 2 of the License, or
# (at your option) any later version.
#                  https://www.gnu.org/licenses/
# ****************************************************************************


from functools import cached_property
from sage.all import *
from semistable_model.finite_schemes import FiniteScheme
from semistable_model.geometry_utils import _apply_matrix, _ult_line_transformation, _uut_line_transformation, _integral_line_transformation, _ult_plane_transformation, _uut_plane_transformation, _integral_plane_transformation, _ult_flag_transformation, _uut_flag_transformation, _integral_flag_transformation, _move_point_and_line_to_001_and_x0, _normalize_by_last_nonzero_entry


def _ordered_weight(support, d):
  r"""
  Test for a positive ratio a/b satisfying all ordered weight inequalities.
  The weights are a(2,-1,-1) + b(1,1,-2). A positive singleton counts.
  """
  lower, upper = QQ.zero(), None
  for i, j, k in support:
    A, B = 3*i-d, d-3*k
    if A > 0:
      lower = max(lower, QQ(-B)/A)
    elif A < 0:
      bound = QQ(-B)/A
      upper = bound if upper is None else min(upper, bound)
    elif B < 0:
      return False
    if upper is not None and (upper <= 0 or upper < lower):
      return False
  return True


def _fresh_name(name, taken):
  # Singular may silently miscompute with a variable named like a parameter.
  while name in taken:
    name += '0'
  return name


def _small_roots(f, limit, names):
  r"""
  Yield one root per orbit of degree at most limit, with its relative degree.
  """
  if not f:
    raise ArithmeticError("unexpected positive-dimensional singular fiber")
  K = f.base_ring()
  if limit == 1:
    for root in f.roots(multiplicities=False):
      yield root, 1
  else:
    for h, _ in f.factor():
      if h.degree() == 1:
        yield -h[0]/h[1], 1
      elif h.degree() == 2:
        name = _fresh_name('root', names + K.variable_names())
        yield K.extension(h.monic(), name).gen(), 2


def _small_points(equations, limit):
  r"""
  Solve a finite projective scheme on three disjoint strata.
  """
  K = equations[0].base_ring()
  names = equations[0].parent().variable_names()
  # Distinct names also avoid expensive coercions to the ternary ring.
  taken = names + K.variable_names()
  R = PolynomialRing(K, (_fresh_name('v', taken), _fresh_name('u', taken)), order='lex')
  t = _fresh_name('t', taken)
  y, x = R.gens()
  affine = [g(x,y,1) for g in equations]
  basis = R.ideal(affine).groebner_basis()
  # Lex eliminates y. Specialize the original generators so repeated
  # roots and several points with the same x need no special treatment.
  elimination = next((g for g in basis if g.degree(y) <= 0), None)
  if not elimination:
    raise ArithmeticError("expected a finite affine singular scheme")
  if not elimination.is_constant():
    for a, n in _small_roots(elimination.univariate_polynomial(), limit, names):
      T = PolynomialRing(a.parent(), t)
      fiber = gcd([T(g(a,T.gen(),1)) for g in equations])
      for b, _ in _small_roots(fiber, limit//n, names):
        E = b.parent()
        yield [E(a), b, E.one()]

  T = PolynomialRing(K, t)
  infinity = gcd([T(g(T.gen(),1,0)) for g in equations])
  for a, _ in _small_roots(infinity, limit, names):
    yield [a, a.parent().one(), a.parent().zero()]
  if all(not g(1,0,0) for g in equations):
    yield [K.one(), K.zero(), K.zero()]


class ProjectivePlaneCurve:
  r"""
  Construct a projective plane curve to the following conditions.

  INPUT:
  - ``polynomial`` -- homogeneous polynomial in K[x_0, x_1, x_2].
  """

  def __init__(self, polynomial):
    r"""
    Construct a projective plane curve to the following conditions.

    INPUT:
    - ``polynomial`` -- homogeneous polynomial in K[x_0, x_1, x_2].
    """

    if not polynomial.is_homogeneous():
      raise TypeError
    if not len(polynomial.parent().gens()) == 3:
      raise ValueError

    if not polynomial.base_ring().is_field():
      raise ValueError

    self._defining_polynomial = polynomial
    self._degree = polynomial.degree()
    self.polynomial_ring = polynomial.parent()
    self._base_ring = polynomial.base_ring()
    self.projective_plane = ProjectiveSpace(self.polynomial_ring)
    K = self._base_ring
    if self._degree > 0 and K != QQ and K in NumberFields() and not K.is_absolute():
      # The Sage factory attempts unsupported relative factorization.
      from sage.schemes.curves.projective_curve import ProjectivePlaneCurve_field
      self.plane_curve = ProjectivePlaneCurve_field(self.projective_plane, polynomial)
    else:
      self.plane_curve = self.projective_plane.curve(polynomial)
    self._standard_basis = self.polynomial_ring.gens()


  def __repr__(self):
    return f"Projective Plane Curve with defining polynomial {self._defining_polynomial} over {self._base_ring}"


  def base_ring(self):
    return self._base_ring


  def defining_polynomial(self):
    return self._defining_polynomial


  def standard_basis(self):
    return self._standard_basis


  def degree(self):
    return self._degree

  def point(self, P):
    r""" Return the point on the ambient projective plane corresponding to P.
    
    INPUT:

    - ``P`` -- anything that defines a point

    This method is need for compatibility with sage's native Curve class.

    """
    return self.plane_curve(P)

  def base_change(self, R):
    r"""
    Return the base change of `self` to `Spec(R)`.
    """
    R0 = self.base_ring()
    phi = R0.an_embedding(R)
    if phi is None:
      raise NotImplementedError(f"No coercion from the polynomial ring over {self.base_ring()} to the polynomial ring over {R}")
    new_poly = self.defining_polynomial().change_ring(phi)

    # this code didn't work for certain isomorphic finite fields (issue #48)
    # PolRin0 = self.defining_polynomial().parent()
    # var_names = [str(x) for x in self.standard_basis()]
    # PolRin1 = PolynomialRing(R, var_names)
    # phi = PolRin1.coerce_map_from(PolRin0)
    # if phi is None:
    #   raise NotImplementedError(f"No coercion from the polynomial ring over {self.base_ring()} to the polynomial ring over {R}")
    # new_poly = phi(self.defining_polynomial())

    return ProjectivePlaneCurve(new_poly)


  def fano_scheme(self):
    r"""
    Return the Fano scheme of lines in `self`.

    EXAMPLES::
      sage: R.<x,y,z> = GF(2)[]
      sage: f = x * (x + y + z)
      sage: X = ProjectivePlaneCurve(f)
      sage: F1X = X.fano_scheme(); F1X
      Finite Scheme V₊(u1*u2 + u2^2, u0*u2 + u2^2, u1^2 + u1*u2, u0*u1 + u0*u2, u0*u1 + u1^2) over Finite Field of size 2
      sage: F1X.closed_points(defining_ideals=False)
      [Finite Scheme V₊(u2, u1) over Finite Field of size 2,
      Finite Scheme V₊(u1 + u2, u0 + u2) over Finite Field of size 2]
      sage: F1X.splitting_field()
      Finite Field of size 2

      We can detect hidden line components of `self`.
      sage: f = x^2 + y^2 + z^2 + x*y + x*z + y*z
      sage: X = ProjectivePlaneCurve(f)
      sage: len(X.irreducible_components())
      1
      sage: F1X = X.fano_scheme()
      sage: F1X.closed_points(defining_ideals=False)
      [Finite Scheme V₊(u1^2 + u1*u2 + u2^2, u0 + u1 + u2) over Finite Field of size 2]
      sage: L = F1X.splitting_field();
      Finite Field in z2 of size 2^2
      sage: F1X_L = F1X.base_change(L)
      sage: F1X_L.closed_points(defining_ideals=False)
      [Finite Scheme V₊(u1 + (z2 + 1)*u2, u0 + z2*u2) over Finite Field in z2 of size 2^2,
      Finite Scheme V₊(u1 + z2*u2, u0 + (z2 + 1)*u2) over Finite Field in z2 of size 2^2]
      sage: X_L = X.base_change(L)
      sage: X_L.irreducible_components()
      [Projective Plane Curve with defining polynomial (z2 + 1)*x + z2*y + z over Finite Field in z2 of size 2^2,
      Projective Plane Curve with defining polynomial z2*x + (z2 + 1)*y + z over Finite Field in z2 of size 2^2]
    """
    F = self.defining_polynomial()

    # Create the dual ring K[u0,u1,u2].
    Ru = PolynomialRing(self.base_ring(), names='u0,u1,u2')
    u0, u1, u2 = Ru.gens()

    # Create K[u0,u1,u2][x0,x1,x2].
    Rx = F.parent().change_ring(Ru)
    x0,x1,x2 = Rx.gens()

    # Substitute x -> u \times x and extract coefficients.
    cross_prod = [u1*x2 - u2*x1,
                  u2*x0 - u0*x2,
                  u0*x1 - u1*x0]
    G = F(cross_prod)
    return FiniteScheme(Ru.ideal(G.coefficients()))


  def splitting_field_of_line_components(self):
    r"""
    Return the minimal field extension of the base field
    of `self` where all line components of the base change
    of `self` to an algebraic closure are defined.

    EXAMPLES::
      sage: R.<x,y,z> = GF(2)[]
      sage: f = x * (x + y + z)
      sage: X = ProjectivePlaneCurve(f)
      sage: L = X.splitting_field_of_line_components(); L
      Finite Field of size 2
      sage: X.irreducible_components()
      [Projective Plane Curve with defining polynomial x over Finite Field of size 2,
      Projective Plane Curve with defining polynomial x + y + z over Finite Field of size 2]

      sage: f = x^2 + y^2 + z^2 + x*y + x*z + y*z
      sage: X = ProjectivePlaneCurve(f)
      sage: len(X.irreducible_components())
      1
      sage: L = X.splitting_field_of_line_components(); L
      Finite Field in z2 of size 2^2
      sage: X_L = X.base_change(L)
      sage: X_L.irreducible_components()
      [Projective Plane Curve with defining polynomial (z2 + 1)*x + z2*y + z over Finite Field in z2 of size 2^2,
      Projective Plane Curve with defining polynomial z2*x + (z2 + 1)*y + z over Finite Field in z2 of size 2^2]
    """
    F1X = self.fano_scheme()
    if F1X.is_empty():
      return self.base_ring()
    return F1X.splitting_field()


  def splitting_field_of_singular_points(self):
    r"""
    Return the minimal field extension of the base field
    of `self` where all singularities of the reduced
    subscheme of `self` are rational.

    .. NOTE::
    Over a perfect field a reduced scheme is geometrically
    reduced. Thus, as long as the base field of `self` is
    perfect, this method returns the minimal field extension
    where all singularities of `self` are rational.

    EXAMPLES::
      sage: R.<x,y,z> = GF(2)[]
      sage: f = x^2 + z^2 + x*y
      sage: X = ProjectivePlaneCurve(f)
      sage: X.splitting_field_of_singular_points()
      Finite Field of size 2
      sage: X.is_smooth()
      True
      sage:
      sage: f = (x*y + z^2) * (x^2 + x*y + y^2)
      sage: X = ProjectivePlaneCurve(f)
      sage: L = X.splitting_field_of_singular_points(); L
      Finite Field in z2 of size 2^2
      sage: X_L = X.base_change(L)
      sage: X_L.singular_points()
      [(0 : 0 : 1), (z2 : z2 + 1 : 1), (z2 + 1 : z2 : 1)]
      sage: X.singular_points()
      [(0 : 0 : 1)]
      sage: 
      sage: f = x^4 + x^2*y^2 + y^4 + x*y*z^2 + x*z^3 + y*z^3 + z^4
      sage: X = ProjectivePlaneCurve(f)
      sage: L = X.splitting_field_of_singular_points(); L
      Finite Field in z2 of size 2^2
      sage: X_L = X.base_change(L)
      sage: X_L.singular_points()
      [(z2 : 1 : 0), (z2 + 1 : 1 : 0)]
      sage: X.singular_points()
      []
    """
    J = self.reduced_subscheme().singular_subscheme_defining_ideal()
    return FiniteScheme(J).splitting_field()


  def stability_field(self):
    r"""
    Return a field extension of the base field of `self` where
    at least one semiinstability is defined if there exists a
    semiinstability over the algebraic closure of the base field.

    EXAMPLES::
      sage: R.<x,y,z> = GF(2)[]
      sage: f = (x*y + z^2) * (x^2 + x*y + y^2)
      sage: X = ProjectivePlaneCurve(f)
      sage: L = X.stability_field(); L
      Finite Field in z2 of size 2^2
      sage: X_L = X.base_change(L)
      sage: X_L.rational_semiinstability()
      Projective flag given by [z2, z2 + 1, 1] and z2*x + y
      sage: X.rational_semiinstability()
      None
    """
    if not (self.base_ring().is_field() and self.base_ring().is_finite()):
      raise NotImplementedError(f"{self.base_ring()} is not a finite field.")

    d1 = self.splitting_field_of_line_components().degree()
    d2 = self.splitting_field_of_singular_points().degree()
    p = self.base_ring().characteristic()
    return GF(p**lcm(d1,d2))


  def tangent_cone(self, P):
    r"""
    Return the tangent cone of self at the point `P`.

    INPUT:
    - ``P`` -- a point on `self`.

    EXAMPLES::
      sage: R.<x0,x1,x2> = GF(3)[]
      sage: f = x0^2*x2 - x1^3
      sage: X = ProjectivePlaneCurve(f); X
      Projective Plane Curve with defining polynomial -x1^3 + x0^2*x2
      sage: P = [0,0,1]
      sage: C = X.tangent_cone(P); C
      Tangent cone of Projective Plane Curve with defining polynomial -x1^3 + x0^2*x2 at [0, 0, 1]
      sage: C.defining_polynomial()
      x^2

      sage: R.<x0,x1,x2> = QQ[]
      sage: f = (x0-3*x2)^2*x2 - (x1+5*x2)^3
      sage: X = ProjectivePlaneCurve(f); X
      Projective Plane Curve with defining polynomial -x1^3 + x0^2*x2 - 15*x1^2*x2 - 6*x0*x2^2 - 75*x1*x2^2 - 116*x2^3
      sage: P = [3,-5,1]
      sage: C = X.tangent_cone(P); C
      Tangent cone of Projective Plane Curve with defining polynomial -x1^3 + x0^2*x2 - 15*x1^2*x2 - 6*x0*x2^2 - 75*x1*x2^2 - 116*x2^3 at [3, -5, 1]
      sage: C.defining_polynomial()
      x^2

      sage: R.<x0,x1,x2> = QQ[]
      sage: f = x1^2*x2 - x0^3 - x0^2*x2
      sage: X = ProjectivePlaneCurve(f); X
      Projective Plane Curve with defining polynomial -x0^3 - x0^2*x2 + x1^2*x2
      sage: P = [0,0,1]
      sage: C = X.tangent_cone(P); C
      Tangent cone of Projective Plane Curve with defining polynomial -x0^3 - x0^2*x2 + x1^2*x2 at [0, 0, 1]
      sage: C.defining_polynomial()
      -x^2 + y^2

      sage: R.<x0,x1,x2> = GF(7)[]
      sage: f = x0^4 + x1^4 + x2^4
      sage: X = ProjectivePlaneCurve(f); X
      Projective Plane Curve with defining polynomial x0^4 + x1^4 + x2^4
      sage: P = [1,2,4]
      sage: C = X.tangent_cone(P); C
      Tangent cone of Projective Plane Curve with defining polynomial x0^4 + x1^4 + x2^4 at [2, 4, 1]
      sage: C.defining_polynomial()
      -3*x - 3*y
    """

    return PPC_TangentCone(self, P)


  def is_smooth(self):
    r"""
    Return `True` if `self` is smooth and `False` otherwise.

    EXAMPLES::
      sage: R.<x0,x1,x2> = QQ[]
      sage: f = x1^2*x2 - x0^3 - x0^2*x2
      sage: X = ProjectivePlaneCurve(f); X
      Projective Plane Curve with defining polynomial -x0^3 - x0^2*x2 + x1^2*x2
      sage: X.is_smooth()
      False

      sage: R.<x0,x1,x2> = GF(7)[]
      sage: f = x0^4 + x1^4 + x2^4
      sage: X = ProjectivePlaneCurve(f); X
      Projective Plane Curve with defining polynomial x0^4 + x1^4 + x2^4
      sage: X.is_smooth()
      True
    """
    return self.plane_curve.is_smooth()


  def is_reduced(self):
    r"""
    Return `True` if `self` is reduced and `False` otherwise.

    EXAMPLES::
      sage: R.<x0,x1,x2> = QQ[]
      sage: f = x0^4 + x1^4 + x2^4
      sage: X = ProjectivePlaneCurve(f); X
      Projective Plane Curve with defining polynomial x0^4 + x1^4 + x2^4
      sage: X.is_reduced()
      True

      sage: R.<x0,x1,x2> = GF(2)[]
      sage: f = x0^4 + x1^4 + x2^4
      sage: X = ProjectivePlaneCurve(f); X
      Projective Plane Curve with defining polynomial x0^4 + x1^4 + x2^4
      sage: X.is_reduced()
      False

      sage: R.<x0,x1,x2> = QQ[]
      sage: f = (x0 + x1)^2*(x1 + x2)
      sage: X = ProjectivePlaneCurve(f); X
      Projective Plane Curve with defining polynomial x0^2*x1 + 2*x0*x1^2 + x1^3 + x0^2*x2 + 2*x0*x1*x2 + x1^2*x2
      sage: X.is_reduced()
      False
    """

    return not any(multiplicity > 1 for factor, multiplicity in self._decompose)


  def is_irreducible(self):
    r"""
    Return `True` if `self` is irreducible and `False` otherwise.

    EXAMPLES::
      sage: R.<x0,x1,x2> = QQ[]
      sage: f = x0^4 + x1^4 + x2^4
      sage: X = ProjectivePlaneCurve(f); X
      Projective Plane Curve with defining polynomial x0^4 + x1^4 + x2^4
      sage: X.is_irreducible()
      True

      sage: R.<x0,x1,x2> = GF(2)[]
      sage: f = x0^4 + x1^4 + x2^4
      sage: X = ProjectivePlaneCurve(f); X
      Projective Plane Curve with defining polynomial x0^4 + x1^4 + x2^4
      sage: X.is_irreducible()
      False

      sage: R.<x0,x1,x2> = QQ[]
      sage: f = (x0 + x1)*(x1 + x2)
      sage: X = ProjectivePlaneCurve(f); X
      Projective Plane Curve with defining polynomial x0*x1 + x1^2 + x0*x2 + x1*x2
      sage: X.is_irreducible()
      False
    """

    if len(self._decompose) > 1:
      return False
    return self.is_reduced()


  def is_conic(self):
    r"""
    Return `True` if `self` is a conic.

    EXAMPLES::
      sage: R.<x,y,z> = QQ[]
      sage: X = ProjectivePlaneCurve(x^2 + x*y + z^2)
      sage: X.is_conic()
      True
      sage: X = ProjectivePlaneCurve(x^3 + y^3 + z^3)
      sage: X.is_conic()
      False
    """
    return self.degree() == 2


  def is_git_semistable(self):
    r"""
    Return `True` if `self` is semistable and `False` otherwise.

    EXAMPLES::
    A nodal cubic is semistable.
      sage: R.<x0,x1,x2> = QQ[]
      sage: f = x1^2*x2 + x0^3 + x0^2*x2
      sage: X = ProjectivePlaneCurve(f)
      sage: X.is_git_semistable()
      True

    A cuspidal cubic is unstable.
      sage: R.<x0,x1,x2> = GF(2)[]
      sage: f = x1^2*x2 + x0^3 + x0^2*x2
      sage: X = ProjectivePlaneCurve(f)
      sage: X.is_git_semistable()
      False
      sage:
      sage: R.<x0,x1,x2> = GF(3)[]
      sage: f = x0^3 + x1^2 * x2
      sage: X = ProjectivePlaneCurve(f)
      sage: X.is_git_semistable()
      False

      sage: R.<x0,x1,x2> = QQ[]
      sage: f = x0^4 + x1^4 + x2^4
      sage: X = ProjectivePlaneCurve(f)
      sage: X.is_git_semistable()
      True
      sage:
      sage: f = (x0^2 + x1*x2)^2
      sage: X = ProjectivePlaneCurve(f)
      sage: X.is_git_semistable()
      True
    """

    if self.is_smooth():
      return True
    elif self.instability() is not None:
      return False
    return True


  def is_git_stable(self):
    r"""
    Test geometric GIT stability over a finite field, QQ or a number field.

    Both unstable and strictly semistable curves return `False`, even when
    no witness flag is defined over the base field.

    EXAMPLES::
    A smooth curve of degree at least three is stable.
      sage: from semistable_model.curves.plane_curves import ProjectivePlaneCurve
      sage: R.<x0,x1,x2> = QQ[]
      sage: f = x0^4 + x1^4 + x2^4
      sage: X = ProjectivePlaneCurve(f)
      sage: X.is_git_stable()
      True

    A singular but stable curve.
      sage: R.<x0,x1,x2> = QQ[]
      sage: f = x0^4 + x0*x1^2*x2 + x0*x1*x2^2
      sage: X = ProjectivePlaneCurve(f)
      sage: X.is_git_stable()
      True

    A nonreduced but stable curve.
      sage: R.<x0,x1,x2> = QQ[]
      sage: f = (x0^4 + x1^3*x2 + x2^4)^2
      sage: X = ProjectivePlaneCurve(f)
      sage: X.is_git_stable()
      True

    A properly semistable curve.
      sage: R.<x0,x1,x2> = QQ[]
      sage: f = (x0^2 + x1*x2)^2
      sage: X = ProjectivePlaneCurve(f)
      sage: X.is_git_stable()
      False

    Smooth conics and a quartic with conjugate witness points::

      sage: R.<x,y,z> = GF(2)[]
      sage: ProjectivePlaneCurve(x*y+z^2).is_git_stable()
      False
      sage: ProjectivePlaneCurve((x*y+z^2)*(x^2+x*y+y^2)).is_git_stable()
      False
    """

    # Smoothness avoids extension arithmetic over finite fields. On dense
    # rational forms a separate Jacobian test can dominate elimination.
    K = self.base_ring()
    sparse_rational = K == QQ and self.defining_polynomial().number_of_terms() <= 4
    if self.degree() > 3 and (K.is_finite() or sparse_rational):
      if self.is_smooth():
        return True
    return self._geometric_stability(True)


  def _geometric_stability(self, use_hasse):
    d, K = self.degree(), self.base_ring()
    if d <= 0:
      raise ValueError("expected a nonzero form of positive degree")
    if d <= 2:
      return False
    if not K.is_finite() and K not in NumberFields():
      raise NotImplementedError("expected a finite field, QQ or a number field")
    F = self.defining_polynomial()
    names = self.polynomial_ring.variable_names()
    if not K.is_finite() and K != QQ and not K.is_absolute():
      A = K.absolute_field(_fresh_name('absolute', names + K.variable_names()))
      G = F.map_coefficients(A.structure()[1], A)
      return ProjectivePlaneCurve(G)._geometric_stability(use_hasse)

    # Over a perfect field a reduced K-factor stays geometrically reduced.
    # A heavy factor has degree at most three. In degree three it accounts
    # for the entire form and a singular cubic has a double point.
    for H, e in self._decompose:
      if 3*e < d:
        continue
      if H.degree() == 1:
        return False
      if H.degree() == 3:
        return ProjectivePlaneCurve(H).is_smooth()
      if 2*e == d or not ProjectivePlaneCurve(H).is_smooth():
        return False

    # Only witness points have degree <= 2. See documentation/git_stability.md
    # for the common-basis argument and exclusion of smooth support points.
    reduced = prod(H for H, _ in self._decompose)
    equations = self._singular_equations(reduced, use_hasse)
    if K.is_finite():
      E = GF(K.order()**2, _fresh_name('quadratic', names))
      embedding = K.an_embedding(E)
      G = F.map_coefficients(embedding, E)
      equations = [g.map_coefficients(embedding, E) for g in equations]
      return not any(self._witness_at(P, G) for P in _small_points(equations, 1))

    for P in _small_points(equations, 2):
      E = P[0].parent()
      if E == K:
        G = F
      elif E.is_absolute():
        G = F.map_coefficients(E.coerce_map_from(K), E)
      else:
        A = E.absolute_field(_fresh_name('absolute', names + E.variable_names()))
        embed = A.structure()[1]
        P = [embed(c) for c in P]
        G = F.map_coefficients(embed * E.coerce_map_from(K), A)
      if self._witness_at(P, G):
        return False
    return True


  def _singular_equations(self, reduced, use_hasse):
    equations = [reduced, *reduced.gradient()]
    if use_hasse and self.degree() >= 6:
      equations.extend(self._hasse_derivatives(int(self.degree()) // 3))
    return equations


  def _witness_at(self, P, F):
    r"""
    Use F over the residue field without constructing and factoring a new curve.
    """
    d = self.degree()
    m, cone, back = self._local_initial_form(P, F)
    if 3*m >= 2*d:
      return True
    if 3*m <= d:
      return False
    # The initial term with least x0 exponent r forces
    # a(3r-d) >= b(2d-3m) > 0. Thus r > d/3 > m/2 and
    # the unique possible tangent descends to the perfect residue field.
    L = self._dominant_tangent(cone, back)
    if L is None:
      return False
    T = ProjectiveFlag(F.base_ring(), P, L).move_to_e2_x0()
    G = _apply_matrix(T, F)
    return _ordered_weight(G.exponents(), d)


  def rational_semiinstability(self):
    r"""
    Return a semiinstability defined over the base field
    of `self` if it exists.

    EXAMPLES::
      sage: R.<x,y,z> = QQ[]
      sage: f = z^2*y - x^3
      sage: X = ProjectivePlaneCurve(f)
      sage: X.rational_semiinstability()
      Projective flag given by [0, 1, 0]
      sage:
      sage: f = (x^2 + x*y + z^2)^7
      sage: X = ProjectivePlaneCurve(f)
      sage: X.rational_semiinstability()
      Projective flag given by [0, 1, 0] and x

    There might be no rational semiinstability although the
    curve is not stable.
      sage: R.<x,y,z> = GF(2)[]
      sage: f = (x*y + z^2) * (x^2 + x*y + y^2)
      sage: X = ProjectivePlaneCurve(f)
      sage: X.rational_semiinstability()
      None
      sage: X_L = X.base_change(GF(2^2))
      sage: X_L.rational_semiinstability()
      Projective flag given by [z2, z2 + 1, 1] and z2*x + y
    """
    if self.is_smooth():
      return None

    # X_red is smooth conic.
    if self.degree() % 2 == 0 and self.number_of_irred_comp() == 1:
      X_red = self.reduced_subscheme()
      if X_red.is_conic(): # irreducible conic is smooth
        P = X_red.rational_point()
        if P is not None:
          L = X_red.tangent_cone(P).embedded_lines()[0][0]
          return ProjectiveFlag(self.base_ring(), P, L)

    # Search for a line of multiplicity d/3.
    if self.degree() % 3 == 0:
      for L, m in self.line_components():
        if m == self.degree() / 3:
          return ProjectiveFlag(self.base_ring(), None, L)

    # Search for point of multiplicity 2d/3 or a point
    # of multiplicity d/3 < m <= 2d/3 and a line in the
    # tangent cone of multiplicity >= m/2.
    for P in self._reduced_singular_points:
      m = self.multiplicity(P)
      if m == 2 * self.degree() / 3:
        return ProjectiveFlag(self.base_ring(), P, None)
      elif m > self.degree() / 3:
        for L, L_mult in PPC_TangentCone(self, P).embedded_lines():
          if L_mult >= m / 2:
            proj_flag = ProjectiveFlag(self.base_ring(), P, L)
            if proj_flag.is_semiunstable(self):
              return proj_flag

    return None


  def _local_initial_form(self, P, F=None):
    r"""
    Return the multiplicity, binary initial form and substitution back
    into projective coordinates at the rational point `P`.

    On the chart `x_j=1`, translate the two remaining coordinates to
    put `P` at the origin. The order of vanishing is the least degree
    with a nonzero homogeneous part, and that part defines the tangent
    cone. Substituting `x_i-P_i x_j` for each local variable embeds its
    lines back in the plane (after normalizing `P_j=1`).

    The expansion is shared within one visit to a point. Only the
    candidate list and curve factorization are cached across searches,
    so large translated polynomials are not retained on the curve.

    EXAMPLES::

      sage: R.<x,y,z> = GF(2)[]
      sage: X = ProjectivePlaneCurve((x+y)^2*y + z^3)
      sage: m, cone, back = X._local_initial_form([1, 1, 0])
      sage: m, cone, cone(*back)
      (2, x^2, x^2 + y^2)
    """
    if F is None:
      F = self.defining_polynomial()
    R = F.parent()
    j, point = _normalize_by_last_nonzero_entry([F.base_ring()(c) for c in P])
    u, v = [i for i in range(3) if i != j]
    x = R.gens()
    args = list(x)
    args[j] = R.one()
    args[u], args[v] = x[u] + point[u], x[v] + point[v]
    parts = F(*args).homogeneous_components()
    m = min(parts)
    args[j] = x[j]
    args[u], args[v] = x[u] - point[u]*x[j], x[v] - point[v]*x[j]
    return m, parts[m], args


  def _dominant_tangent(self, cone, back):
    r"""
    Return the embedded tangent of multiplicity strictly greater than
    half the cone degree, or `None`. A squarefree block of exponent
    `e` and degree `r` contributes `er` to the degree. Thus a qualifying
    block must itself be linear and there can be at most one.
    """
    if cone.base_ring() == QQ or cone.base_ring().is_finite():
      try:
        from sage.libs.singular.function_factory import singular_function
        factors, powers = singular_function('sqrfree')(cone)
        blocks = zip(factors, powers)
      except (ImportError, NotImplementedError, TypeError):
        blocks = cone.factor()
    else:
      blocks = cone.factor()
    for factor, exponent in blocks:
      if factor.degree() == 1 and 2*exponent > cone.degree():
        return factor(*back)
    return None


  def _hasse_derivatives(self, order):
    r"""
    Yield all nonzero Hasse derivatives of positive total order at
    most ``order``, including mixed derivatives.

    The coefficient of `T^\alpha` in `F(X+T)` is obtained by multiplying
    each monomial by the product of the three integer binomial
    coefficients and subtracting `\alpha` from its exponent vector.
    No factorial is divided out in the base field.

    EXAMPLES::

      sage: R.<x,y,z> = GF(2)[]
      sage: X = ProjectivePlaneCurve(x^2*z^4 + y^5*z + x^6)
      sage: [g(0,0,1) for g in X._hasse_derivatives(2) if g(0,0,1)]
      [1]
      sage: X.instability() is not None
      True
      sage: X._filtered_singular_points
      [(1 : 0 : 1)]
      sage: X.instability(use_hasse=False) is not None
      True
      sage: len(X._reduced_singular_points)
      2
    """
    from math import comb
    terms = self.defining_polynomial().dict()
    for n in range(1, order + 1):
      for i in range(n + 1):
        for j in range(n - i + 1):
          k = n - i - j
          derivative = self.polynomial_ring({
            (a-i, b-j, c-k): value * comb(a, i) * comb(b, j) * comb(c, k)
            for (a, b, c), value in terms.items() if a >= i and b >= j and c >= k
          })
          if derivative:
            yield derivative


  @cached_property
  def _filtered_singular_points(self):
    r"""
    Filter the reduced singular locus before enumerating rational points.

    At a point of the reduced curve the constant Taylor coefficient
    vanishes. Multiplicity greater than `r=\lfloor d/3\rfloor` is then
    equivalent to vanishing of the Hasse derivatives through order `r`
    of the *original* equation, including component multiplicities.
    Indeed, on a chart with nonzero coordinate the homogeneous equation
    differs from the affine one by a unit, so their local orders agree.
    This criterion works in every characteristic.

    Cache the resulting list separately so an unfiltered search still
    sees every reduced singular point. If the backend lacks a required
    operation, the ordinary search checks multiplicities point by point.
    """
    reduced = self.reduced_subscheme().defining_polynomial()
    try:
      equations = self._singular_equations(reduced, True)
      return self.projective_plane.subscheme(equations).rational_points()
    except (NotImplementedError, AttributeError, TypeError, ImportError):
      return self._reduced_singular_points


  def instability(self, *, use_hasse=True):
    r"""
    Return an instability of `self` or `None` if `self` is
    semistable.

    Set ``use_hasse=False`` to search all rational singular points of
    the reduced curve. By default, in degree at least six we first
    impose the Hasse derivative equations when supported. Below degree
    six every reduced singular point already has multiplicity greater
    than `d/3`. Both paths retain the complete factorization of the
    defining polynomial and the same strict multiplicity tests.

    EXAMPLES::
      sage: R.<x0,x1,x2> = QQ[]
      sage: f = x1^2*x2 - x0^3 - x0^2*x2
      sage: X = ProjectivePlaneCurve(f); X
      Projective Plane Curve with defining polynomial -x0^3 - x0^2*x2 + x1^2*x2
      sage: X.instability()
      sage:

      sage: R.<x0,x1,x2> = GF(3)[]
      sage: f = x0^3 + x1^2 * x2
      sage: X = ProjectivePlaneCurve(f); X
      Projective Plane Curve with defining polynomial x0^3 + x1^2*x2
      sage: X.instability()
      Projective flag given by [0, 0, 1] and x1

      sage: R.<x0,x1,x2> = GF(2)[]
      sage: f = x0^4 + x1^4 + x2^4
      sage: X = ProjectivePlaneCurve(f); X
      Projective Plane Curve with defining polynomial x0^4 + x1^4 + x2^4
      sage: X.instability()
      Projective flag given by x0 + x1 + x2
    """

    # Search for a line of multiplicity > d/3.
    for Y, m in self._decompose:
      if Y.degree() == 1 and m > self.degree() / 3:
        return ProjectiveFlag(self.base_ring(), None, Y)

    # Check points of multiplicity > d/3.
    candidates = (self._filtered_singular_points if use_hasse and self.degree() >= 6
                  else self._reduced_singular_points)
    for P in candidates:
      m, cone, back = self._local_initial_form(P)
      if 3*m > 2*self.degree():
        return ProjectiveFlag(self.base_ring(), P, None)
      if 3*m > self.degree():
        L = self._dominant_tangent(cone, back)
        if L is not None:
          flag = ProjectiveFlag(self.base_ring(), P, L)
          if flag.is_unstable(self):
            return flag

    return None


  def elementary_instability_direction(self, shape):
    r"""
    Return the element `lambda` of the base ring of `self` such
    that `self` has an instability diagonalized by the basis
    corresponding to the elementary matrix `T_{ij}(lambda)` where
    i, j = shape.

    INPUT:
    - ``shape`` -- a pair `(i, j)` of distinct integers in {0, 1, 2}.

    OUTPUT:
    - ``lambda`` -- an element of self.base_ring() such that there
                    is an instability diagonalized by the basis
                    (x_0, x_1, x_2) * T_{ij}(lambda),
                    where
                    i = shape[0],
                    j = shape[1],
                    (x_0, x_1, x_2) = self.standard_basis(),
                    and `T_{ij}(lambda)` is the elementary matrix with
                    `lambda` at the (i,j)-th position.

    EXAMPLES::
      sage: R.<x0,x1,x2> = GF(2)[]
      sage: f = x1^2*x2 + x0^3 + x0^2*x2
      sage: X = ProjectivePlaneCurve(f); X
      Projective Plane Curve with defining polynomial x0^3 + x0^2*x2 + x1^2*x2
      sage: X.elementary_instability_direction((1,0))
      1
      sage: X.elementary_instability_direction((2,0))
      None
      sage: X.elementary_instability_direction((2,1))
      None

      sage: R.<x0,x1,x2> = QQ[]
      sage: f = x1^2*x2 - x0^3
      sage: X = ProjectivePlaneCurve(f); X
      Projective Plane Curve with defining polynomial -x0^3 + x1^2*x2
      sage: X.elementary_instability_direction((1,0))
      None
      sage: X.elementary_instability_direction((2,0))
      0
      sage: X.elementary_instability_direction((2,1))
      None

    REMARK:
    This method does not search for instabilities that are
    diagonalized by self.standard_basis().
    """

    if shape[0] == shape[1]:
      raise ValueError(f"The entries of {shape} must be distinct.")

    i, j = shape
    k = 3 - i - j
    x_i = self.standard_basis()[i]
    x_j = self.standard_basis()[j]
    x_k = self.standard_basis()[k]

    # Search for a line of multiplicity > d/3.
    for G, m in self._decompose:
      if G.degree() == 1 and m > self.degree() / 3:
        G_vars = set(G.variables())
        if G_vars == {x_j, x_i}:
          return G[x_i] / G[x_j]
        if m > 2 * self.degree() / 3 and G_vars.issuperset({x_j, x_i}):
          return G[x_i] / G[x_j]

    # Search for a point of multiplicity > 2d/3 or a point
    # of multiplicity d/3 < m <= 2d/3 and a line in the
    # tangent cone of multiplicity >= m/2.
    X_red_sing = self._reduced_singular_points
    for P in X_red_sing:
      m = self.multiplicity(P)
      if m > 2 * self.degree() / 3 and P[j] != 0 and P[i] != 0 and P[k] == 0:
        return -P[j] / P[i]
      elif m > self.degree() / 3:
        for L, L_mult in PPC_TangentCone(self, P).embedded_lines():
          if L_mult > m / 2 and ProjectiveFlag(self.base_ring(), P, L).is_unstable(self):
            L_vars = set(L.variables())
            if L_vars == {x_j, x_i}:
              lambda_L = L[x_i] / L[x_j]
              if P[j] == 0 and P[i] == 0:
                return lambda_L
              elif P[k] == 0 and P[i] != 0:
                lambda_P = -P[j] / P[i]
                if lambda_L == lambda_P:
                  return lambda_L
            elif L_vars == {x_k}:
              if P[i] != 0 and P[k] == 0:
                return -P[j] / P[i]

    return None


  def reduced_subscheme(self):
    r"""
    Return the reduced subscheme of `self` as a projective plane curve.

    EXAMPLES::
      sage: R.<x0,x1,x2> = GF(2^3)[]
      sage: f = (x0^2 + x1*x2)^2
      sage: X = ProjectivePlaneCurve(f); X
      Projective Plane Curve with defining polynomial x0^4 + x1^2*x2^2
      sage: X.reduced_subscheme()
      Projective Plane Curve with defining polynomial x0^2 + x1*x2

      sage: R.<x0,x1,x2> = GF(2)[]
      sage: f = x0^4 + x1^4 + x2^4
      sage: X = ProjectivePlaneCurve(f); X
      Projective Plane Curve with defining polynomial x0^4 + x1^4 + x2^4
      sage: X.reduced_subscheme()
      Projective Plane Curve with defining polynomial x0 + x1 + x2

      sage: R.<x0,x1,x2> = QQ[]
      sage: f = x0^4 + x1^4 + x2^4
      sage: X = ProjectivePlaneCurve(f); X
      Projective Plane Curve with defining polynomial x0^4 + x1^4 + x2^4
      sage: X.reduced_subscheme()
      Projective Plane Curve with defining polynomial x0^4 + x1^4 + x2^4
    """

    f = prod(factor for factor, multiplicity in self._decompose)

    return ProjectivePlaneCurve(f)


  def irreducible_components(self):
    r"""
    Return the list of irreducible components of `self`.

    Note that the components are objects of :class:`IntegralProjectivePlaneCurve`.

    EXAMPLES::
      sage: R.<x0,x1,x2> = GF(2^3)[]
      sage: f = x0^4 + x1^4 + x2^4
      sage: X = ProjectivePlaneCurve(f); X
      Projective Plane Curve with defining polynomial x0^4 + x1^4 + x2^4
      sage: X.irreducible_components()
      [Projective Plane Curve with defining polynomial x0 + x1 + x2]

      sage: R.<x0,x1,x2> = QQ[]
      sage: f = x0^4 + x1^4 + x2^4
      sage: X = ProjectivePlaneCurve(f); X
      Projective Plane Curve with defining polynomial x0^4 + x1^4 + x2^4
      sage: X.irreducible_components()
      [Projective Plane Curve with defining polynomial x0^4 + x1^4 + x2^4]

      sage: R.<x0,x1,x2> = QQ[]
      sage: f = (x0 + x1)*(x1 - x2)
      sage: X = ProjectivePlaneCurve(f); X
      Projective Plane Curve with defining polynomial x0*x1 + x1^2 - x0*x2 - x1*x2
      sage: X.irreducible_components()
      [Projective Plane Curve with defining polynomial -x1 + x2,
       Projective Plane Curve with defining polynomial x0 + x1]
    """
    from semistable_model.curves.integral_plane_curves import IntegralProjectivePlaneCurve
    return [IntegralProjectivePlaneCurve(factor)
            for factor, _ in self._decompose]


  def number_of_irred_comp(self):
    r"""
    Return the number of irreducible components of `self`.

    EXAMPLES::
      sage: R.<x,y,z> = QQ[]
      sage: f = (x + y) * y * (y + z)
      sage: X = ProjectivePlaneCurve(f)
      sage: X.number_of_irred_comp()
      3
      sage: len(X.irreducible_components())
      3
    """
    return len(self._decompose)


  def line_components(self):
    r"""
    Return the line components of `self`.
    """
    return [(ProjectivePlaneCurve(factor), multiplicity)
            for factor, multiplicity in self._decompose
            if factor.degree() == 1]


  def nonreduced_components(self):
    r"""
    Return the list of nonreduced components with corresponding
    multiplicities of `self`.

    OUTPUT:
    A list of tuples `(m, Y)` where `Y` is an irreducible component
    contained in `self` with multiplicity `m` such that m > 1.

    EXAMPLES::
      sage: R.<x0,x1,x2> = QQ[]
      sage: f = (x0 + x1)*x2^2
      sage: X = ProjectivePlaneCurve(f); X
      Projective Plane Curve with defining polynomial x0*x2^2 + x1*x2^2
      sage: X.nonreduced_components()
      [(2, Projective Plane Curve with defining polynomial x2)]

      sage: R.<x0,x1,x2> = GF(2^3)[]
      sage: f = x0^4 + x1^4 + x2^4
      sage: X = ProjectivePlaneCurve(f); X
      Projective Plane Curve with defining polynomial x0^4 + x1^4 + x2^4
      sage: X.nonreduced_components()
      [(4, Projective Plane Curve with defining polynomial x0 + x1 + x2)]

      sage: R.<x0,x1,x2> = QQ[]
      sage: f = x0^3 * (x1 + x2)^2 * x2
      sage: X = ProjectivePlaneCurve(f); X
      Projective Plane Curve with defining polynomial x0^3*x1^2*x2 + 2*x0^3*x1*x2^2 + x0^3*x2^3
      sage: X.nonreduced_components()
      [(2, Projective Plane Curve with defining polynomial x1 + x2),
       (3, Projective Plane Curve with defining polynomial x0)]

      sage: R.<x0,x1,x2> = QQ[]
      sage: f = (x0 + x1)*(x1 - x2)
      sage: X = ProjectivePlaneCurve(f); X
      Projective Plane Curve with defining polynomial x0*x1 + x1^2 - x0*x2 - x1*x2
      sage: X.nonreduced_components()
      []
    """

    return [(multiplicity, ProjectivePlaneCurve(factor))
            for factor, multiplicity in self._decompose
            if multiplicity > 1]


  def rational_point(self):
    r"""
    Return a rational point if it exists and `None` otherwise.

    EXAMPLES::
      sage: R.<x,y,z> = QQ[]
      sage: X = ProjectivePlaneCurve(x^2 + y^2 + z^2)
      sage: X.rational_point()
      None
      sage: X = ProjectivePlaneCurve(x^2 + x*y + z^2)
      sage: X.rational_point()
      (0 : 1 : 0)
    """
    if not self.is_conic():
      raise NotImplementedError("Only implemented for conics.")

    C = Conic(self.base_ring(), self.defining_polynomial())
    try:
      return C.rational_point()
    except ValueError:
      return None


  def rational_points(self):
    r"""
    Return the list of rational points of `self`.
    """

    return self.plane_curve.rational_points()


  def singular_points(self):
    r"""
    Return the list of singular points of `self`.

    EXAMPLES::
      sage: R.<x0,x1,x2> = QQ[]
      sage: f = x0^4 + x1^4 + x2^4
      sage: X = ProjectivePlaneCurve(f); X
      Projective Plane Curve with defining polynomial x0^4 + x1^4 + x2^4
      sage: X.singular_points()
      []

      sage: R.<x0,x1,x2> = GF(2)[]
      sage: f = x0^4 + x1^4 + x2^4
      sage: X = ProjectivePlaneCurve(f); X
      Projective Plane Curve with defining polynomial x0^4 + x1^4 + x2^4
      sage: X.singular_points()
      [(0 : 1 : 1), (1 : 0 : 1), (1 : 1 : 0)]
    """

    return self.plane_curve.singular_points()


  def singular_subscheme_defining_ideal(self):
    r"""
    Return the defining ideal of the singular subscheme
    of `self`.

    EXAMPLES::
      sage: R.<x,y,z> = QQ[]
      sage: f = x^2 + z^2 + x*y
      sage: X = ProjectivePlaneCurve(f)
      sage: X.singular_subscheme_defining_ideal()
      Ideal (x^2 + x*y + z^2, 2*x + y, x, 2*z) of Multivariate Polynomial Ring in x, y, z over Rational Field
      sage: f.factor()
    """
    F = self.defining_polynomial()
    R = F.parent()
    return R.ideal([F] + F.gradient())


  def is_A2_singularity(self, P):
    r"""
    Return `True` if `P` is a singular point of type A2
    in the Arnold's notation and `False` otherwise.

    EXAMPLES::
      sage: R.<x0,x1,x2> = QQ[]
      sage: f = x1^2*x2 - x0^3
      sage: X = ProjectivePlaneCurve(f); X
      Projective Plane Curve with defining polynomial -x0^3 + x1^2*x2
      sage: X.is_A2_singularity([0,0,1])
      True

      sage: R.<x0,x1,x2> = QQ[]
      sage: f = x1^2*x2 - x0^3 - x0^2*x2
      sage: X = ProjectivePlaneCurve(f); X
      Projective Plane Curve with defining polynomial -x0^3 - x0^2*x2 + x1^2*x2
      sage: X.is_A2_singularity([0,0,1])
      False

      sage: R.<x0,x1,x2> = QQ[]
      sage: f = (x1*x2 + x0^2)*(x1*x2 - x0^2)
      sage: X = ProjectivePlaneCurve(f); X
      Projective Plane Curve with defining polynomial -x0^4 + x1^2*x2^2
      sage: X.is_A2_singularity([0,0,1])
      False

      sage: R.<x0,x1,x2> = GF(2)[]
      sage: f = (x0^2 + x1*x2)^2
      sage: X = ProjectivePlaneCurve(f); X
      Projective Plane Curve with defining polynomial x0^4 + x1^2*x2^2
      sage: X.is_A2_singularity([0,0,1])
      False
    """
    P = list(P)
    if not any(P):
      return ValueError(f"{P} does not define a point on the projective plane.")

    if self.multiplicity(P) != 2:
      return False

    tangent_lines = self.tangent_cone(P).embedded_lines()
    if len(tangent_lines) != 1:
      return False
    P_tangent_line = tangent_lines[0][0]

    components = []
    for G, m in self._decompose:
      if G(P) == 0:
        if m >= 2:
          return False
        components.append(G)
    if len(components) >= 2:
      return False

    F = components[0]
    K = F.base_ring()
    T = _move_point_and_line_to_001_and_x0(K, P, P_tangent_line)
    f = _apply_matrix(T, F)
    R = PolynomialRing(K, 'x,y')
    x, y = R.gens()
    f = f(x, y, 1)
    f = R(f)

    AA = AffineSpace(R)
    C = AA.curve(f)
    P = AA(0,0)
    B = C.blowup(P)
    C_tilde = B[0][1]
    AA_tilde = C_tilde.ambient_space()
    Q = AA_tilde(0,0)

    return C_tilde.is_smooth(Q)


  def rational_cusps(self):
    r"""
    Return the list of all rational A2 singularities on `self`.

    EXAMPLES::
      sage: R.<x,y,z> = QQ[]
      sage: f = (z*y^2 - x^3) * (z*(y - z)^2 - (x - z)^3) * ((y - z)^2 - x^2)
      sage: X = ProjectivePlaneCurve(f)
      sage: X.rational_cusps()
      [Projective flag given by [0, 0, 1] and y]
      sage: 
      sage: f = (z*y^2 - x^3) * (z*y^2 - (x - z)^3) * ((y - 2*z)^2 - x^2)
      sage: X = ProjectivePlaneCurve(f)
      sage: X.rational_cusps()
      [Projective flag given by [0, 0, 1] and y,
      Projective flag given by [1, 0, 1] and y]
    """
    X_red_sing = self.reduced_subscheme().singular_points()
    cusp_points = [P for P in X_red_sing if self.is_A2_singularity(P)]
    cusps = []
    for P in cusp_points:
      L = self.tangent_cone(P).embedded_lines()[0][0]
      cusps.append(ProjectiveFlag(self.base_ring(), P, L))
    return cusps


  def cusps(self):
    r"""
    Return the list of all A2 singularities on `self`.

    EXAMPLES::
      sage: R.<x,y,z> = GF(2)[]
      sage: f = y^4 + x^2*y*z + x^2*z^2 + y^2*z^2 + z^4
      sage: X = ProjectivePlaneCurve(f)
      sage: X.cusps()
      [Projective flag given by [0, z2, 1] and x + (z2 + 1)*y + z,
      Projective flag given by [0, z2 + 1, 1] and x + z2*y + z]
      sage: X.cusps()[0].base_ring()
      Finite Field in z2 of size 2^2
    """
    return self.base_change(
      self.splitting_field_of_singular_points()).rational_cusps()


  def multiplicity(self, P):
    r"""
    Return the multiplicity of `self` at the point `P`, i.e. the
    degree of the tangent cone at `P`.

    INPUT:
    - ``P`` -- a point on the projective plane.

    EXAMPLES::
      sage: R.<x0,x1,x2> = QQ[]
      sage: P = [0,0,1]
      sage: f = x0*x2^2 + x0^2*x1
      sage: X = ProjectivePlaneCurve(f); X
      Projective Plane Curve with defining polynomial x0^2*x1 + x0*x2^2
      sage: X.multiplicity(P)
      1
      sage: 
      sage: f = x0^2*x2^2 + x0^2*x1^2
      sage: X = ProjectivePlaneCurve(f); X
      Projective Plane Curve with defining polynomial x0^2*x1^2 + x0^2*x2^2
      sage: X.multiplicity(P)
      2
      sage: 
      sage: f = x0^3*x2 + x0^2*x1^2
      sage: X = ProjectivePlaneCurve(f); X
      Projective Plane Curve with defining polynomial x0^2*x1^2 + x0^3*x2
      sage: X.multiplicity(P)
      3
    """

    return self.plane_curve.multiplicity(P)


  def flags(self):
    r"""
    Return a generator object of flags attached to `self`.

    EXAMPLES::
    A properly semistable quartic.
      sage: R.<x0,x1,x2> = QQ[]
      sage: f = (x0^2 + x1*x2)^2
      sage: X = ProjectivePlaneCurve(f)
      sage: list(X.flags())
      []

    An unstable cubic.
      sage: f = (x0 - x1)^2 * x2
      sage: X = ProjectivePlaneCurve(f)
      sage: list(X.flags())
      [Projective flag given by [1, 1, 0] and x0 - x1]
    """

    # Search for a line of multiplicity > d/3.
    for Y, m in self._decompose:
      if Y.degree() == 1 and m > self.degree() / 3:
        yield ProjectiveFlag(self.base_ring(), None, Y)

    # Search for a point of multiplicity > 2d/3 or a point
    # of multiplicity d/3 < m <= 2d/3 and a line in the
    # tangent cone of multiplicity >= m/2.
    X_red_sing = self._reduced_singular_points
    for P in X_red_sing:
      m = self.multiplicity(P)
      if m > 2 * self.degree() / 3:
        yield ProjectiveFlag(self.base_ring(), P, None)
      elif m > self.degree() / 3:
        for L, L_mult in PPC_TangentCone(self, P).embedded_lines():
          if L_mult > m / 2:
            yield ProjectiveFlag(self.base_ring(), P, L)


  def full_flags(self):
    r"""
    Return a generator object of full flags attached to `self`.
    """

    # Search of multiplicity d/3 < m <= 2d/3 and a line
    # in the tangent cone of multiplicity >= m/2.
    X_red_sing = self._reduced_singular_points
    for P in X_red_sing:
      m = self.multiplicity(P)
      if m > self.degree() / 3:
        for L, L_mult in PPC_TangentCone(self, P).embedded_lines():
          if L_mult > m / 2:
            yield ProjectiveFlag(self.base_ring(), P, L)


  def instabilities(self):
    r"""
    Return a list of pseudo-instabilities of `self` which are
    instabilities.
    """
    return [F for F in self.flags() if F.is_unstable(self)]


  @cached_property
  def _decompose(self):
    r"""
    Return the factored form of self.defining_polynomial().

    EXAMPLES::
      sage: R.<x0,x1,x2> = QQ[]
      sage: f = x0 * x1^2 * (x0 * x1 + x2^2)
      sage: X = ProjectivePlaneCurve(f); X
      Projective Plane Curve with defining polynomial x0^2*x1^3 + x0*x1^2*x2^2
      sage: X._decompose
      [(x0, 1), (x1, 2), (x0*x1 + x2^2, 1)]
    """

    return list(self.defining_polynomial().factor())


  @cached_property
  def _reduced_singular_points(self):
    r"""
    Return the list of singular points of the reduced subscheme
    of `self`.
    """

    return self.reduced_subscheme().singular_points()



class PPC_TangentCone:
  r"""
  Construct the tangent cone of a projective plane curve at a point
  to the following conditions.

  INPUT:
  - ``projective_plane_curve`` -- a projective plane curve.
  - ``P`` -- a point in the projective plane.

    EXAMPLES::
      sage: R.<x,y,z> = QQ[]
      sage: f = (y-z)^2*z - (x-2*z)^3 - (x-2*z)^2*z
      sage: X = ProjectivePlaneCurve(f); X
      Projective Plane Curve with defining polynomial -x^3 + 5*x^2*z + y^2*z - 8*x*z^2 - 2*y*z^2 + 5*z^3
      sage: P = [2,1,1]
      sage: PPC_TangentCone(X, P)
      Tangent cone of Projective Plane Curve with defining polynomial -x^3 + 5*x^2*z + y^2*z - 8*x*z^2 - 2*y*z^2 + 5*z^3 at [2, 1, 1]

      sage: R.<x,y,z> = QQ[]
      sage: f = (y*z - x^2)*(y*z + x^2)
      sage: X = ProjectivePlaneCurve(f); X
      Projective Plane Curve with defining polynomial -x^4 + y^2*z^2
      sage: P = [0,0,1]
      sage: PPC_TangentCone(X, P)
      Tangent cone of Projective Plane Curve with defining polynomial -x^4 + y^2*z^2 at [0, 0, 1]
  """

  def __init__(self, projective_plane_curve, P):
    r"""
    Construct the tangent cone of a projective plane curve at a point
    to the following conditions.

    INPUT:
    - ``projective_plane_curve`` -- a projective plane curve.
    - ``P`` -- a point in the projective plane.

    EXAMPLES::
      sage: R.<x,y,z> = QQ[]
      sage: f = (y-z)^2*z - (x-2*z)^3 - (x-2*z)^2*z
      sage: X = ProjectivePlaneCurve(f); X
      Projective Plane Curve with defining polynomial -x^3 + 5*x^2*z + y^2*z - 8*x*z^2 - 2*y*z^2 + 5*z^3
      sage: P = [2,1,1]
      sage: PPC_TangentCone(X, P)
      Tangent cone of Projective Plane Curve with defining polynomial -x^3 + 5*x^2*z + y^2*z - 8*x*z^2 - 2*y*z^2 + 5*z^3 at [2, 1, 1]

      sage: R.<x,y,z> = QQ[]
      sage: f = (y*z - x^2)*(y*z + x^2)
      sage: X = ProjectivePlaneCurve(f); X
      Projective Plane Curve with defining polynomial -x^4 + y^2*z^2
      sage: P = [0,0,1]
      sage: PPC_TangentCone(X, P)
      Tangent cone of Projective Plane Curve with defining polynomial -x^4 + y^2*z^2 at [0, 0, 1]
    """

    # Convert to list
    P = list(P)
    if projective_plane_curve.defining_polynomial()(P) != 0:
      raise ValueError

    self.projective_plane_curve = projective_plane_curve
    self.base_ring = projective_plane_curve.base_ring()
    self.polynomial_ring = PolynomialRing(self.base_ring, ['x', 'y'])
    self.gen1, self.gen2 = self.polynomial_ring.gens()

    # Coerce coordinates to self.base_ring
    for i in range(3):
      P[i] = self.base_ring(P[i])

    # Find the maximal index, i_max, with P[i_max] != 0 and normalize by P[i_max]
    self.affine_patch, self.normalized_point = _normalize_by_last_nonzero_entry(P)


  def __repr__(self):
    return f"Tangent cone of {self.projective_plane_curve} at {self.normalized_point}"


  def defining_polynomial(self):
    r"""
    Return the defining polynomial of `self`.

    EXAMPLES::
      A nodal cubic with node at (2:1:1).
      sage: R.<x,y,z> = QQ[]
      sage: f = (y-z)^2*z - (x-2*z)^3 - (x-2*z)^2*z
      sage: X = ProjectivePlaneCurve(f); X
      Projective Plane Curve with defining polynomial -x^3 + 5*x^2*z + y^2*z - 8*x*z^2 - 2*y*z^2 + 5*z^3
      sage: P = [2,1,1]
      sage: C = PPC_TangentCone(X, P); C
      Tangent cone of Projective Plane Curve with defining polynomial -x^3 + 5*x^2*z + y^2*z - 8*x*z^2 - 2*y*z^2 + 5*z^3 at [2, 1, 1]
      sage: h = C.defining_polynomial(); h
      -x^2 + y^2
      sage: h.parent()
      Multivariate Polynomial Ring in x, y over Rational Field
      sage: h.factor()
      (-1) * (x - y) * (x + y)

    A cuspidal cubic with cusp at (2:1:1).
      sage: R.<x,y,z> = QQ[]
      sage: f = (y-z)^2*z - (x-2*z)^3
      sage: X = ProjectivePlaneCurve(f); X
      Projective Plane Curve with defining polynomial -x^3 + 6*x^2*z + y^2*z - 12*x*z^2 - 2*y*z^2 + 9*z^3
      sage: P = [2,1,1]
      sage: C = PPC_TangentCone(X, P); C
      Tangent cone of Projective Plane Curve with defining polynomial -x^3 + 6*x^2*z + y^2*z - 12*x*z^2 - 2*y*z^2 + 9*z^3 at [2, 1, 1]
      sage: h = C.defining_polynomial(); h
      y^2
      sage: h.parent()
      Multivariate Polynomial Ring in x, y over Rational Field

    A quartic with tacnode at (0:0:1).
      sage: R.<x,y,z> = QQ[]
      sage: f = (y*z - x^2)*(y*z + x^2)
      sage: X = ProjectivePlaneCurve(f); X
      Projective Plane Curve with defining polynomial -x^4 + y^2*z^2
      sage: P = [0,0,1]
      sage: C = PPC_TangentCone(X, P); C
      Tangent cone of Projective Plane Curve with defining polynomial -x^4 + y^2*z^2 at [0, 0, 1]
      sage: h = C.defining_polynomial(); h
      y^2
      sage: h.parent()
      Multivariate Polynomial Ring in x, y over Rational Field
    """

    PPC_equation = self.projective_plane_curve.defining_polynomial()
    dehomogenization = [self.gen1, self.gen2]
    dehomogenization.insert(self.affine_patch, self.polynomial_ring(0))
    dehomogenization_translated = []

    for i in range(3):
      dehomogenization_translated.append(dehomogenization[i] + self.normalized_point[i])

    f = PPC_equation(dehomogenization_translated)
    f_homo_comp_dict = f.homogeneous_components()
    minimal_degree = min(f_homo_comp_dict.keys())
    tangent_cone_polynomial = f_homo_comp_dict[minimal_degree]

    return tangent_cone_polynomial


  def embedded_polynomial(self):
    r"""
    Return the defining polynomial of the embedding of `self` into
    the projective plane at the point `self.normalized_point`.

    EXAMPLES::
    A nodal cubic with node at (2:1:1).
      sage: R.<x,y,z> = QQ[]
      sage: f = (y-z)^2*z - (x-2*z)^3 - (x-2*z)^2*z
      sage: X = ProjectivePlaneCurve(f); X
      Projective Plane Curve with defining polynomial -x^3 + 5*x^2*z + y^2*z - 8*x*z^2 - 2*y*z^2 + 5*z^3
      sage: P = [2,1,1]
      sage: C = PPC_TangentCone(X, P); C
      Tangent cone of Projective Plane Curve with defining polynomial -x^3 + 5*x^2*z + y^2*z - 8*x*z^2 - 2*y*z^2 + 5*z^3 at [2, 1, 1]
      sage: h = C.embedded_polynomial(); h
      -x^2 + y^2 + 4*x*z - 2*y*z - 3*z^2
      sage: h(P)
      0
      sage: h.factor()
      (-x + y + z) * (x + y - 3*z)
      sage: h(x + 2, y + 1, 1)
      -x^2 + y^2
      sage: C.defining_polynomial()
      -x^2 + y^2

    A cuspidal cubic with cusp at (2:1:1).
      sage: R.<x,y,z> = QQ[]
      sage: f = (y-z)^2*z - (x-2*z)^3
      sage: X = ProjectivePlaneCurve(f); X
      Projective Plane Curve with defining polynomial -x^3 + 6*x^2*z + y^2*z - 12*x*z^2 - 2*y*z^2 + 9*z^3
      sage: P = [2,1,1]
      sage: C = PPC_TangentCone(X, P); C
      Tangent cone of Projective Plane Curve with defining polynomial -x^3 + 6*x^2*z + y^2*z - 12*x*z^2 - 2*y*z^2 + 9*z^3 at [2, 1, 1]
      sage: h = C.embedded_polynomial(); h
      y^2 - 2*y*z + z^2
      sage: h(P)
      0
      sage: h.factor()
      (y - z)^2
      sage: h(x + 2, y + 1, 1)
      y^2
      sage: C.defining_polynomial()
      y^2

    A quartic with tacnode at (0:0:1).
      sage: R.<x,y,z> = QQ[]
      sage: f = (y*z - x^2)*(y*z + x^2)
      sage: X = ProjectivePlaneCurve(f); X
      Projective Plane Curve with defining polynomial -x^4 + y^2*z^2
      sage: P = [0,0,1]
      sage: C = PPC_TangentCone(X, P); C
      Tangent cone of Projective Plane Curve with defining polynomial -x^4 + y^2*z^2 at [0, 0, 1]
      sage: h = C.embedded_polynomial(); h
      y^2
      sage: h(P)
      0
      sage: C.defining_polynomial()
      y^2

    MATHEMATICAL INTERPRETATION:
    First, let
      F = self.projective_plane_curve.defining_polynomial(),
      K = self.projective_plane_curve.base_ring(),
      P = self.normalized_point,
      j = self.affine_patch,
      x_0, x_1, x_2 = self.projective_plane_curve.standard_basis().
    Then P[j] = 1 and for all j < i <= 2 we have
      P[i] = 0.
    Further, we set y_0 = x_0, y_1 = x_1, y_2 = x_2, y_j = 1 and 
      f = F(y_0 + P[0]*y_j, y_1 + P[1]*y_j, y_2 + P[2]*y_j).
    This is the dehomogenization of F to the affine patch j and the
    subsequent translation of the point P to the origin in this affine
    patch. Thus,
      f = _apply_matrix(T, F, affine_patch = j)
    with
      T = _ult_line_transformation(K, P).
    Now let TanCon be the homogeneous component of f of the lowest degree,
    i.e. TanCon is the homogeneous polynomial defining the tangent cone of
    self.projective_plane_curve at the point P. We view TanCon as a polynomial
    in K[x_0, x_1, x_2], although it does not depend on x_j. Let e_j be the
    j-th standard basis vector. Then we have
      TanCon(e_j) = 0 and e_j*T = P.
    Now we define
      TanCon_P = TanCon(x_0 - P[0]*x_j, x_1 - P[1]*x_j, x_2 - P[2]*x_j),
    i.e.
      TanCon_P = _apply_matrix(T.inverse(), TanCan).
    In particular,
      TanCon_P(P) = TanCon(e_j) = 0.
    Moreover, the dehomogenization of TanCon_P to the affine patch j is the
    translation of TanCon from the origin to the point P.            
    """

    T = _ult_line_transformation(self.base_ring, self.normalized_point)
    T_inverse = T.inverse()
    F = self.projective_plane_curve.defining_polynomial()
    f = _apply_matrix(T, F, self.affine_patch)
    f_homo_comp_dict = f.homogeneous_components()
    minimal_degree = min(f_homo_comp_dict.keys())
    tangent_cone_polynomial = f_homo_comp_dict[minimal_degree]

    return _apply_matrix(T.inverse(), tangent_cone_polynomial)


  def line_components(self):
    r"""
    Return linear factors of the defining polynomial of `self`.

    OUTPUT:
    A list of tuples `(L, m)` where `L` is a line contained
    in `self` with multiplicity `m`.

    EXAMPLES::
    A nodal cubic with node at (2:1:1).
      sage: R.<x,y,z> = QQ[]
      sage: f = (y-z)^2*z - (x-2*z)^3 - (x-2*z)^2*z
      sage: X = ProjectivePlaneCurve(f); X
      Projective Plane Curve with defining polynomial -x^3 + 5*x^2*z + y^2*z - 8*x*z^2 - 2*y*z^2 + 5*z^3
      sage: P = [2,1,1]
      sage: C = PPC_TangentCone(X, P); C
      Tangent cone of Projective Plane Curve with defining polynomial -x^3 + 5*x^2*z + y^2*z - 8*x*z^2 - 2*y*z^2 + 5*z^3 at [2, 1, 1]
      sage: C.line_components()
      [(x - y, 1), (x + y, 1)]
      sage: h = C.defining_polynomial(); h
      -x^2 + y^2
      sage: h.factor()
      (-1) * (x - y) * (x + y)

    A cuspidal cubic with cusp at (2:1:1).
      sage: R.<x,y,z> = QQ[]
      sage: f = (y-z)^2*z - (x-2*z)^3
      sage: X = ProjectivePlaneCurve(f); X
      Projective Plane Curve with defining polynomial -x^3 + 6*x^2*z + y^2*z - 12*x*z^2 - 2*y*z^2 + 9*z^3
      sage: P = [2,1,1]
      sage: C = PPC_TangentCone(X, P); C
      Tangent cone of Projective Plane Curve with defining polynomial -x^3 + 6*x^2*z + y^2*z - 12*x*z^2 - 2*y*z^2 + 9*z^3 at [2, 1, 1]
      sage: C.line_components()
      [(y, 2)]
      sage: h = C.defining_polynomial(); h
      y^2

    A quartic with tacnode at (0:0:1).
      sage: R.<x,y,z> = QQ[]
      sage: f = (y*z - x^2)*(y*z + x^2)
      sage: X = ProjectivePlaneCurve(f); X
      Projective Plane Curve with defining polynomial -x^4 + y^2*z^2
      sage: P = [0,0,1]
      sage: C = PPC_TangentCone(X, P); C
      Tangent cone of Projective Plane Curve with defining polynomial -x^4 + y^2*z^2 at [0, 0, 1]
      sage: C.line_components()
      [(y, 2)]
      sage: h = C.defining_polynomial(); h
      y^2
    """

    L = []
    tangent_cone_polynomial = self.defining_polynomial()
    for factor, factor_multiplicity in list(tangent_cone_polynomial.factor()):
      if factor.degree() == 1:
        L.append((factor, factor_multiplicity))

    return L


  def embedded_lines(self):
    r"""
    Return linear factors of the polynomial self.embedded_polynomial().

    OUTPUT:
    A list of tuples `(L, m)` where `L` is a line contained with
    multiplicity `m`in the embedding of `self` into the projective
    plane at the point `self.normalized_point`.

    EXAMPLES::
    A nodal cubic with node at (2:1:1).
      sage: R.<x,y,z> = QQ[]
      sage: f = (y-z)^2*z - (x-2*z)^3 - (x-2*z)^2*z
      sage: X = ProjectivePlaneCurve(f); X
      Projective Plane Curve with defining polynomial -x^3 + 5*x^2*z + y^2*z - 8*x*z^2 - 2*y*z^2 + 5*z^3
      sage: P = [2,1,1]
      sage: C = PPC_TangentCone(X, P); C
      Tangent cone of Projective Plane Curve with defining polynomial -x^3 + 5*x^2*z + y^2*z - 8*x*z^2 - 2*y*z^2 + 5*z^3 at [2, 1, 1]
      sage: C.embedded_lines()
      [(-x + y + z, 1), (x + y - 3*z, 1)]
      sage: C.line_components()
      [(x - y, 1), (x + y, 1)]

    A cuspidal cubic with cusp at (2:1:1).
      sage: R.<x,y,z> = QQ[]
      sage: f = (y-z)^2*z - (x-2*z)^3
      sage: X = ProjectivePlaneCurve(f); X
      Projective Plane Curve with defining polynomial -x^3 + 6*x^2*z + y^2*z - 12*x*z^2 - 2*y*z^2 + 9*z^3
      sage: P = [2,1,1]
      sage: C = PPC_TangentCone(X, P); C
      Tangent cone of Projective Plane Curve with defining polynomial -x^3 + 6*x^2*z + y^2*z - 12*x*z^2 - 2*y*z^2 + 9*z^3 at [2, 1, 1]
      sage: C.embedded_lines()
      [(y - z, 2)]
      sage: C.line_components()
      [(y, 2)]

    A quartic with tacnode at (0:0:1).
      sage: R.<x,y,z> = QQ[]
      sage: f = (y*z - x^2)*(y*z + x^2)
      sage: X = ProjectivePlaneCurve(f); X
      Projective Plane Curve with defining polynomial -x^4 + y^2*z^2
      sage: P = [0,0,1]
      sage: C = PPC_TangentCone(X, P); C
      Tangent cone of Projective Plane Curve with defining polynomial -x^4 + y^2*z^2 at [0, 0, 1]
      sage: C.embedded_lines()
      [(y, 2)]
      sage: C.line_components()
      [(y, 2)]
    """

    L = []
    tangent_cone_polynomial = self.embedded_polynomial()
    for factor, factor_multiplicity in list(tangent_cone_polynomial.factor()):
      if factor.degree() == 1:
        L.append((factor, factor_multiplicity))

    return L


class ProjectiveFlag:
  r"""
  Construct a projective flag to the following conditions.

  INPUT:
  - ``projective_point`` -- a point in the projective plane.
  - ``linear_form`` -- a linear form defining a line in the projective plane.
  """

  def __init__(self, base_ring, projective_point=None, linear_form=None):
    r"""
    Construct a projective flag to the following conditions.

    INPUT:
    - ``base_ring`` -- a ring `R`.
    - ``projective_point`` -- a point in the projective plane over `R`.
    - ``linear_form`` -- a linear form over `R` defining a line in the projective plane.

    EXAMPLES::
      sage: ProjectiveFlag(QQ, [1,2,3])
      Projective flag given by [1, 2, 3]

      sage: R.<x0,x1,x2> = QQ[]
      sage: ProjectiveFlag(QQ, linear_form = x0 + 2*x1 - x2)
      Projective flag given by x0 + 2*x1 - x2
      sage:
      sage: ProjectiveFlag(QQ, [1,1,3], x0 + 2*x1 - x2)
      Projective flag given by [1, 1, 3] and x0 + 2*x1 - x2
    """

    if projective_point is None and linear_form is None:
      raise ValueError("Both arguments are None")

    if projective_point is not None:
      proj_P_list = list(projective_point)
      if linear_form is not None and linear_form(proj_P_list) != 0:
        raise ValueError(
          f"{projective_point} is not a point on the projective line given by {linear_form}")

    self._base_ring = base_ring
    if projective_point is not None:
      self.point = proj_P_list
    else:
      self.point = None
    self.line = linear_form


  def __repr__(self):
    if self.point == None:
      return f"Projective flag given by {self.line}"
    elif self.line == None:
      return f"Projective flag given by {self.point}"
    else:
      return f"Projective flag given by {self.point} and {self.line}"


  def base_ring(self):
    return self._base_ring


  def dimension(self):
    r"""
    Return the dimension of `self`.

    EXAMPLES::
      sage: P = ProjectiveFlag(QQ, [1,2,3])
      sage: P.dimension()
      0

      sage: R.<x0,x1,x2> = QQ[]
      sage: L = ProjectiveFlag(QQ, linear_form = x0 + 2*x1 - x2)
      sage: L.dimension()
      0
      sage: L
      sage: ProjectiveFlag(QQ, [1,1,3], x0 + 2*x1 - x2).dimension()
      1
    """

    if self.point is None or self.line is None:
      return 0
    return 1


  def move_to_e2_x0(self):
    r"""
    Return an invertible matrix moving `self` to the
    projective flag given by the point (0:0:1) and the
    line V_+(x0).
    """
    if self.dimension() == 0:
      raise NotImplementedError("Only implemented for flags of dimension 1.")
    K = self.base_ring()
    P = self.point
    L = self.line
    return _move_point_and_line_to_001_and_x0(K, P, L)


  def move_to_e0_x2(self):
    r"""
    Return an invertible matrix moving `self` to the
    projective flag given by the point (1:0:0) and the
    line V_+(x_2)
    """
    P = [[0,0,1],
         [0,1,0],
         [1,0,0]]
    return matrix(self.base_ring(), P) * self.move_to_e2_x0()


  def base_change_matrix(self, matrix_form = 'ult'):
    r"""
    Return a unipotent matrix transforming a flag given by some
    standard basis vector e_j and some line x_i = 0 to `self`.

    INPUT:
    - ``matrix_form`` -- a list of rational numbers or one of the strings 'ult', 'uut'.

    OUTPUT:
    A unipotent matrix `T`. If `matrix_form` is a list of rational numbers `w`, then
    for all indices i,j the implication
    (w[j] - w[i] < 0) \Rightarrow (T[i][j] = 0)
    holds.

    EXAMPLES::
    Define the rings.
      sage: K.<a,b,c,A,B,C> = QQ[]
      sage: K = K.fraction_field()
      sage: R.<x0,x1,x2> = K[]

    Unipotent lower triangular base change matrices.
      sage: P = [a,b,c]
      sage: L = A*x0 + B*x1 - (a*A/c + b*B/c)*x2
      sage: L(P)
      0
      sage: F = ProjectiveFlag(K, P, L)
      sage: T = F.base_change_matrix('ult')
      sage: T = F.base_change_matrix('ult'); T
      [     1      0      0]
      [(-B)/A      1      0]
      [   a/c    b/c      1]
      sage: c * vector([0,0,1]) * T
      (a, b, c)
      sage: L(list(vector([x0,x1,x2]) * T))
      A*x0
      sage:
      sage: P = [a,b,0]
      sage: L = A*x0 - (a*A/b)*x1 + C*x2
      sage: L(P)
      0
      sage: F = ProjectiveFlag(K, P, L)
      sage: T = F.base_change_matrix('ult'); T
      [     1      0      0]
      [   a/b      1      0]
      [(-C)/A      0      1]
      sage: b * vector([0,1,0]) * T
      (a, b, 0)
      sage: L(list(vector([x0,x1,x2]) * T))
      A*x0
      sage:
      sage: P = [a,0,0]
      sage: L = B*x1 + C*x2
      sage: L(P)
      0
      sage: F = ProjectiveFlag(K, P, L)
      sage: T = F.base_change_matrix('ult'); T
      [     1      0      0]
      [     0      1      0]
      [     0 (-C)/B      1]
      sage: a * vector([1,0,0]) * T
      (a, 0, 0)
      sage: L(list(vector([x0,x1,x2]) * T))
      B*x1
      sage:
      sage: P = [a,b,c]
      sage: L = -(b*B/a + c*C/a)*x0 + B*x1 + C*x2
      sage: L(P)
      0

    Unipotent upper triangular base change matrices.
      sage: F = ProjectiveFlag(K, P, L)
      sage: T = F.base_change_matrix('uut'); T
      [     1    b/a    c/a]
      [     0      1 (-B)/C]
      [     0      0      1]
      sage: a * vector([1,0,0]) * T
      (a, b, c)
      sage: L(list(vector([x0,x1,x2]) * T))
      C*x2
      sage:
      sage: P = [0,b,c]
      sage: L = A*x0 - (c*C/b)*x1 + C*x2
      sage: L(P)
      0
      sage: F = ProjectiveFlag(K, P, L)
      sage: T = F.base_change_matrix('uut'); T
      [     1      0 (-A)/C]
      [     0      1    c/b]
      [     0      0      1]
      sage: b * vector([0,1,0]) * T
      (0, b, c)
      sage: L(list(vector([x0,x1,x2]) * T))
      C*x2
      sage:
      sage: P = [0,0,c]
      sage: L = A*x0 + B*x1
      sage: L(P)
      0
      sage: F = ProjectiveFlag(K, P, L)
      sage: T = F.base_change_matrix('uut'); T
      [     1 (-A)/B      0]
      [     0      1      0]
      [     0      0      1]
      sage: c * vector([0,0,1]) * T
      (0, 0, c)
      sage: L(list(vector([x0,x1,x2]) * T))
      B*x1

    Integral base change matrices.
      sage: P = [a,b,c]
      sage: L = A*x0 + B*x1 - (a*A/c + b*B/c)*x2
      sage: F = ProjectiveFlag(K, P, L)
      sage: F.base_change_matrix([3,1,2])
      [                1                 0                 0]
      [              a/b                 1               c/b]
      [(a*A + b*B)/(c*A)                 0                 1]
      sage: F.base_change_matrix([2,3,1])
      [     1 (-A)/B      0]
      [     0      1      0]
      [   a/c    b/c      1]
      sage: F.base_change_matrix([1,3,2])
      [                1               b/a               c/a]
      [                0                 1                 0]
      [                0 (a*A + b*B)/(c*B)                 1]
    """
    if self.point is None:
      if matrix_form == 'uut':
        return _uut_plane_transformation(self.line)
      elif matrix_form == 'ult':
        return _ult_plane_transformation(self.line)
      elif isinstance(matrix_form, (list, tuple)):
        return _integral_plane_transformation(self.line, matrix_form)
      else:
        raise ValueError(f"{matrix_form} is an invalid input.")
    elif self.line is None:
      if matrix_form == 'uut':
        return _uut_line_transformation(self.base_ring(), self.point)
      elif matrix_form == 'ult':
        return _ult_line_transformation(self.base_ring(), self.point)
      elif isinstance(matrix_form, (list, tuple)):
        return _integral_line_transformation(self.base_ring(),
                                             self.point,
                                             matrix_form)
      else:
        raise ValueError(f"{matrix_form} is an invalid input.")
    else:
      if matrix_form == 'uut':
        return _uut_flag_transformation(self.point, self.line)
      elif matrix_form == 'ult':
        return _ult_flag_transformation(self.point, self.line)
      elif isinstance(matrix_form, (list, tuple)):
        return _integral_flag_transformation(self.point,
                                             self.line,
                                             matrix_form)
      else:
        raise ValueError(f"{matrix_form} is an invalid input.")


  def is_unstable(self, projective_plane_curve):
    r"""
    Return `True` or `False` depending on whether the base
    change matrix `self.base_change_matrix()` gives rise to
    an instability of `projective_plane_curve`.

    INPUT:
    - ``projective_plane_curve`` -- a projective plane curve.

    ALGORITHM:

    Let `G = F((x_0,x_1,x_2)T)` for the defining polynomial `F` and
    `T` returned by :meth:`base_change_matrix`. We seek balanced rational
    weights `(u,v,-u-v)` giving every monomial of `G` strictly positive
    weight. For exponents `(i,j,k)` the inequality is
    `(i-k)u + (j-k)v > 0`. Positive rescaling preserves all inequalities,
    so bounds on the weights, such as `[-1,1]`, do not affect feasibility.

    Write `(A,B)` for the first coefficient pair. If it vanishes, strict
    positivity is impossible. Otherwise every feasible vector can be
    rescaled to satisfy `Au+Bv=A^2+B^2`. This line is parametrized by
    `(u,v)=(A,B)+t(-B,A)`. Each remaining inequality becomes `c+st>0`,
    giving an open lower or upper bound on `t` when `s` is nonzero.
    A nonempty open interval always contains a rational number. We compare
    bounds by integer cross multiplication and reject coincident endpoints.

    EXAMPLES::

      sage: R.<x,y,z> = QQ[]
      sage: flag = ProjectiveFlag(QQ, [0,0,1], x)
      sage: flag.is_unstable(ProjectivePlaneCurve(x^3 + y^2*z))
      True
      sage: flag.is_unstable(ProjectivePlaneCurve(x*y*z))
      False
      sage: flag.is_unstable(ProjectivePlaneCurve(x^2*y + y*z^2))
      False
      sage: flag.is_unstable(ProjectivePlaneCurve(x^3 + y^3 + z^3))
      False
    """

    if not isinstance(projective_plane_curve, ProjectivePlaneCurve):
      raise TypeError

    T = self.base_change_matrix()
    F = projective_plane_curve.defining_polynomial()
    G = _apply_matrix(T, F)

    support = iter(G.dict())
    i, j, k = next(support)
    A, B = int(i - k), int(j - k)
    if A == B == 0:
      return False

    # Denominator zero represents an unbounded end. Finite denominators
    # are positive, so cross multiplication preserves the inequality.
    lower_num, lower_den = -1, 0
    upper_num, upper_den = 1, 0
    for i, j, k in support:
      a, b = int(i - k), int(j - k)
      c, s = a*A + b*B, b*A - a*B
      if s > 0:
        if -c*lower_den > lower_num*s:
          lower_num, lower_den = -c, s
      elif s < 0:
        if c*upper_den < upper_num*(-s):
          upper_num, upper_den = c, -s
      elif c <= 0:
        return False

      if lower_den and upper_den and lower_num*upper_den >= upper_num*lower_den:
        return False
    return True


  def is_semiunstable(self, projective_plane_curve):
    r"""
    Return `True` or `False` depending on whether the base
    change matrix `self.base_change_matrix()` gives rise to
    an semiinstability of `projective_plane_curve`.

    INPUT:
    - ``projective_plane_curve`` -- a projective plane curve.

    MATHEMATICAL INTERPRETATION:
    First, let
      K = self.base_ring,
      T = self.flag_transformation(),
      F = self.proj_plane_curve.defining_polynomial().
    Furthermore, let
      (x0, x1, x2) = self.proj_plane_curve.standard_basis()
    and
      G = F((x0,x1,x2)*T),
    i.e.
      G = _apply_matrix(T, F).
    For a multi index set I subset NN^3 we can write
      G = sum_{i in I} a_i x0^i0 * x1^i1 * x2^i2
    with a_i != 0 for all i in I. Note that with respect to the new
    basis (x0,x1,x2)*T the flag (self.point, self.line) is given by
    (e_j, x_i). Thus, it yields an semiinstability, if there exists a
    balanced weight vector
      (w0, w1, w2) in QQ^3, i.e. w0 + w1 + w2 = 0 and w != (0,0,0),
    such that
      min(i0*w0 + i1*w1 + i2*w2 : i in I) = 0.
    REMARK. Any nonzero multiple of a balanced weight vector is again
    a balanced weight vector. Thus, it suffices to consider
      (w0, w1, w2) in QQ^3
    wtih
      ||w||_1 = 1.
    Thus, we only have to maximize the function
      min(i0*w0 + i1*w1 + i2*w2 : i in I)
    on the boundary of the cube [-1, 1]^3 and to check whether the
    maximum is 0 or not.
    """

    if not isinstance(projective_plane_curve, ProjectivePlaneCurve):
      raise TypeError

    T = self.base_change_matrix()
    F = projective_plane_curve.defining_polynomial()
    G = _apply_matrix(T, F)

    maximum_is_zero = False
    # positive faces
    for position in range(3):
      for plus_minus in [Integer(-1), Integer(1)]:
        MILP = MixedIntegerLinearProgram(solver='PPL')
        v = MILP.new_variable()
        t = v['minimum']
        MILP.set_objective(t)
        # Conditions to be on
        # {1}x[-1,1]^2, [-1,1]x{1}x[-1,1], [-1,1]^2x{1},
        # {-1}x[-1,1]^2, [-1,1]x{-1}x[-1,1], [-1,1]^2x{-1}
        for i in range(3):
          if i == position:
            MILP.add_constraint(v[i] == plus_minus)
          MILP.add_constraint(-1 <= v[i] <= 1)
        # Condition to be in the zero space
        MILP.add_constraint(sum(v[i] for i in range(3)) == 0)
        # All linear functions are bounded by minimum.
        for exponent in G.exponents():
          lin_func = sum(Integer(i_j) * v[j] for j, i_j in enumerate(exponent))
          MILP.add_constraint(t <= lin_func)
        max_value = MILP.solve()
        if max_value > 0:
          return False
        elif max_value == 0:
          maximum_is_zero = True

    return maximum_is_zero



class PPC_Instability:

  def __init__(self, base_change_matrix, weight_vector, geometric_type = 'not specified'):

    self.base_change_matrix = base_change_matrix
    self.weight_vector = weight_vector
    self.geometric_type = geometric_type


  def get_base_change_matrix(self):
    return self.base_change_matrix


  def get_weight_vector(self):
    return self.weight_vector


  def get_geometric_type(self):
    return self.geometric_type

