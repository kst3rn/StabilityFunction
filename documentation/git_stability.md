# Geometric GIT stability of a plane curve

All geometric arguments take place over an algebraic closure. A witness is
a nonzero balanced weight for which every support monomial has nonnegative
weight in some basis. This includes equality throughout. The public Boolean
test asks for the absence of geometric witnesses. The rational flag methods
have their own strictness and field conventions.

## Ordered weights

Permute coordinates in decreasing weight order. Write the weight as
\(a(2,-1,-1)+b(1,1,-2)\) with \(a,b\ge 0\). In the row-vector convention
the substitution is \(X\mapsto XT\), with the last row representing the
point and the last two rows spanning the line. Changing to another adapted
basis preserves the minimum weight. Each old variable is replaced by a
linear combination of variables with at least its weight, and the inverse
has the same property. Repeated weights allow arbitrary basis changes
inside the tied block.

For a degree \(d\) term with exponents \((i,j,k)\) the weight is
\(a(3i-d)+b(d-3k)\). The two boundary rays test a line of multiplicity
\(3e\ge d\) and a point of multiplicity \(3m\ge 2d\), respectively.
In the interior the inequalities cut out a rational interval in \(a/b>0\).
Its finite endpoints are included except for zero. Any feasible rational
ratio gives integral weights by clearing denominators.

At the point \((0:0:1)\), let \(r\) be the exponent of the line \(x_0=0\)
in the binary initial form. The term \((r,m-r,d-m)\) forces
\(a(3r-d)\ge b(2d-3m)\). Below the point threshold this gives
\(m\ge r>d/3>m/2\), independently of the middle weight's sign. Thus the
only possible tangent is unique, descends to the perfect residue field,
and must be a linear factor there. The preliminary majority test can
admit extra tangents. The interval test discards them. No stronger
multiplicity estimate is needed.

## Components and points

Lines are unstable. A singular conic splits, and a smooth conic can be
written as \(x_0x_2+x_1^2\) over the closure, including in characteristic
two. Both terms have weight zero for \((1,0,-1)\). Taking a positive
power scales minimum weights since the product of initial forms is nonzero.
A smooth curve of degree at least three has neither a line component nor
a point of multiplicity greater than a third of its degree, so is stable.

Over a perfect field each distinct irreducible factor remains reduced.
The product of distinct factors is geometrically reduced as well. A line
meeting the line threshold belongs to a base-field factor of degree at
most three with the same exponent. In degree two it forces singularity.
In degree three the entire form is a power up to scale and the cubic is
singular. Conversely any singular cubic has a geometric double or higher
point. This step catches even a triangle of conjugate lines before any
restriction on point degrees.

Outside the singular locus of the reduced support, a point on the curve
lies on a single smooth branch of multiplicity \(m\). If \(3m>d\) its
component has degree at most two. Lines and pure conic powers have already
been handled. For a smooth conic with residual factors the point threshold
is impossible. An interior witness must use the tangent. In adapted
coordinates both \(x_0x_2\) and \(x_1^2\) occur by smoothness and
irreducibility. The conic contributes at most \(\min(-w_1,2w_1)\le 0\).
The residual form is nonzero at the point, so its pure last-coordinate
term has strictly negative weight. Additivity rules out this witness.

The remaining singular scheme is finite. Its equations include the reduced
form itself even when the characteristic divides its degree. At degree six
and above we also impose all positive Hasse derivatives of the original
equation through order \(\lfloor d/3\rfloor\), before restricting to any
stratum. Their vanishing is equivalent on this scheme to \(3m>d\) by the
Taylor expansion on a chart, since homogenization changes local order by
a unit. In smaller degrees every singular point already qualifies.

## Why quadratic residue fields suffice

With the line boundary excluded, every witness has a unique minimum
index. Two flags can be made coordinate flags in a common basis. For two
different points use vectors representing them. If neither point lies on
the other's line, complete with the line intersection. If exactly one
does, complete with a second vector on the line other than the joining
line. For coincident lines take any vector off the line. Point-only
flags can first be completed arbitrarily.

In this basis both weights belong to the same convex cone given by the
support inequalities. Since their minima differ, along the segment the
minimum must tie somewhere. A nonzero tie at the minimum gives the excluded
line boundary. Thus the segment passes through zero, the weights are
opposite, and neither can have repeated entries. Every support monomial
then has weight zero. The two points are off each other's flag lines.

The associated diagonal one-dimensional torus preserves the curve and
its reduced singular locus. Connectedness forces it to fix each point of
this finite set. With three distinct characters its only projective fixed
points are the three coordinate points, also in positive characteristic.
The third coordinate point lies on the first flag line, so the pairwise
argument excludes it as a witness. There are at most two geometric
**witness points**. Other singular points can have arbitrarily large
orbits. Galois invariance and perfection give the degree bound.

Over a finite field the same embedding into the field of order \(q^2\)
transports the form and equations. Over number fields the solver takes
one representative per orbit. Lexicographic elimination projects the
affine scheme to the first coordinate. The gcd in each fiber uses the
original equations and the tower law bounds the remaining degree. The
strata at infinity, including `(1:0:0)`, are treated separately.
No radical ideal or separating projection is required. Relative fields
are transported through Sage's structure maps, including the coordinates
when a quadratic residue field is converted to an absolute field.

## Measurements and verification

Run in the sage Conda environment from the repository root. The baseline
was local main at `f6471b9`. The two single runs used separate imports.

```sh
baseline=$(mktemp -d)
git archive f6471b9 semistable_model | tar -xf - -C "$baseline"
PYTHONPATH="$baseline:$PYTHONPATH" sage -python scripts/benchmark_git_stability.py single
sage -python scripts/benchmark_git_stability.py single
sage -python scripts/benchmark_git_stability.py compare
sage -python scripts/test_git_stability.py
sage -t --environment semistable_model.curves.plane_curves --random-seed=169308993213725544192959318645139869674 semistable_model/curves/plane_curves.py
sage -t -p 4 --random-seed=253462893330544128221577305128627373651 semistable_model
```

[All 40 timings](git_stability_benchmarks.tsv) use milliseconds in the
format `median[min,max]` followed by the Boolean result when applicable.
Each completed group uses five fresh curves and includes the first call.
The wall limit of ten seconds per group includes process startup and curve
construction. The individual measurements exclude those costs, input
generation and cache priming. Sage's own constructor factors over supported
absolute fields. The benchmark measures the additional cost of stability.
Other jobs ran during parts of the measurements, so small differences
with overlapping ranges should be treated cautiously.

The first two timing columns are the single runs. Subsequent columns come
from a separate comparison run. The three isolated operations are full
factorization, squarefree decomposition and smoothness. The next two
columns include reduced support, filtering and local tests. The unfiltered,
early smoothness and cached full variants each change one choice from full.
The last two columns time production with fresh and primed decomposition.
The dense labels describe two corpus settings. Over QQ the coefficients
start at a power of two and include a deterministic offset. Finite-field
coefficients are random with seed 421.

* Over the 25 degree 4 to 8 cases the median paired ratio of full to
  squarefree end-to-end times was 1.01. Isolated medians were 0.211 and
  0.179 ms. GF(4) nodes took 0.582 versus 3.433 ms in isolation. Sparse
  degree 17 favored blocks, but smoothness often ended the search earlier.
  Keep the existing cached full decomposition with no second decomposition.
* Filtering cut the 12-line GF(101) example from 907 to 127 ms. It cost
  extra on some powers and smooth dense forms. The dense degree 8 QQ
  example timed out without filtering and with a separate smoothness test.
  The filtered full path took 173 ms. Use Hasse derivatives from degree six
  and test smoothness early above degree three over finite fields and on
  rational inputs with at most four terms.
* The old Boolean agreed on every completed comparison except the four
  smooth conics. It raised NotImplementedError on five QQ inputs. Its
  dense degree 8 QQ group timed out. The GF(4) dense degree 12 baseline
  also timed out in an earlier run and completed on repetition.
* The final single run showed higher medians on GF(4) dense degree 7
  and GF(101) smooth degree 4, sparse degree 17 and dense degrees 7 and 12.
  The increases ranged from 0.012 to 0.161 ms, with overlapping ranges.
  All five follow the same smoothness shortcut as the original.
* Independent searches enumerate every incident point and line over the
  chosen finite field and test rays where a support weight vanishes plus
  the two boundaries. GF(4) suffices for the 40 random GF(2) quartics
  and quintics since even a heavy line has orbit size at most two there.
  Six further GF(8) searches probe cubic orbits. The specified GF(2)
  quartic had zero rational witness flags and two conjugate witness points
  over GF(4). The tests also check nonprime embeddings, powers, tangent
  multiplicities, projection fibers and coordinate invariance.
* With the curve environment the module went from 111 failures in 494
  examples to 109 in 498. The two missing failures were the singular and
  nonreduced stable examples over QQ. Default package doctests went from
  697 failures to 689 and retained the whitespace parsing error in
  `plane_curves_valued.PlaneModel.apply_matrix`. Many default examples
  lack imports. Comparing failed examples showed no new failures.
