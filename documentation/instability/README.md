# Plane curve instability experiments

See the [expanded benchmark](grid/README.md) and [test failure diagnosis](grid/diagnostics.md).
Reference commit `360110c`, SageMath 10.6, Debian, Conda environment `sage`.
The original implementation is unchanged. The experimental subclass lives in
`scripts/instability_variants.py`.

## Reference profile

Milliseconds summed over 120 curves per column, one instrumented pass.
[Stage measurements](profile.csv) are in ns. Cold means a new curve object,
warm means a second call on that object. Rings, polynomial inputs, Sage
internals and the interpreter can persist. Startup costs inside methods
can affect this pass.

| Stage | Cold ms | Warm ms |
|---|---:|---:|
| Complete factorization |54.3|0|
| Reduced curve singular points |704.9|0|
| Multiplicity |873.5|614.5|
| Tangent cone construction |202.0|76.7|
| Tangent cone factorization |14.5|14.5|
| Flag coordinate change |25.1|24.3|
| PPL setup, solve and extraction |142.4|133.2|

The profiler wraps the reference methods and splits two methods in memory.
Cone construction includes its own substitutions. The flag change includes
basis selection and substitution for the LP. Reduced equation assembly,
flag construction, loop overhead and validation are outside the stage totals.
The two zero entries are cached properties.

## Method

Twelve families of degrees 2–9 over each of QQ, GF(2), GF(3), GF(4) and GF(9),
each in original coordinates and after a seeded random invertible change.
The corpus includes a cusp, triangle, quartic at the weight boundary, degree-nine
product, multiple line, repeated conic with lines, binary quintic, repeated
tangent, degree-six arrangement, septic, conic and split quadratic. Specialization
can change the singularities or reducedness. The extension-field generator
occurs in both coefficients and transformations. See `corpus()` for equations.

Each variant ran alone against the reference before combination. The timing
pass rotates variant order across four repetitions per input. It measures
only the method call with a monotonic ns clock. Each cold call has a fresh
object, followed by its warm call. Validation is outside the timer.
[Case medians](medians.csv) are in ns. Tables sum these medians and divide
the corresponding reference total by each total. Control uses the experimental
loop with all switches off, including its equivalent integer threshold
comparisons and cache layout. Small differences from control may be noise.

## Algorithms and verification

* **Square** uses Singular's multivariate sqrfree. Products of positive-degree
  blocks give the reduced equation up to a unit. Only blocks with 3e > d
  can contain a qualifying line, and degree-one blocks need no factorization.
* **Hasse** intersects the reduced equation and its gradient with all nonzero
  Hasse derivatives of the original equation of orders 1 through floor(d/3).
  These are Taylor coefficients computed with integer binomials in the field,
  including mixed terms. Vanishing through order r at a curve point means
  multiplicity > r, also in small characteristic. For r < 2 the reduced
  singularity already suffices. The candidate list is cached.
* **Interval** eliminates the third weight by balance. For first support
  normal (A,B) = (i-k,j-k), a zero normal precludes strict positivity.
  Otherwise positive scaling gives (u,v) = (A,B) + t(-B,A). Each remaining
  monomial imposes an open half-line, a tautology or a contradiction.
  Integer cross-products compare endpoints, rejecting equality. Rescaling
  recovers the PPL box bounds. No ordering constraint is added to the LP.
* **Local** translates once on a nonzero affine chart. The lowest nonzero
  homogeneous part gives both multiplicity and binary cone. A squarefree
  block with exponent greater than half the degree must be linear by degree
  counting. Its inverse translation gives the embedded line.
* **Witness checks** use repeated polynomial division for a line and radial
  degree after a direct substitution for a point. For an incident pair the
  checker independently chooses a basis outside the line, inside it, and at
  the point. It requires explicitly positive support weights for a nonzero
  integral combination of (2,-1,-1) and (1,1,-2) with nonnegative coefficients.
  The bounded search only accepts concrete certificates. Existence comparisons
  use the reference, so agreement cannot rule out shared false negatives.

## Results

| Variant | Cold ms | Speedup | Warm ms | Speedup |
|---|---:|---:|---:|---:|
| Reference |2000.97|1.00×|838.91|1.00×|
| Control |2001.85|1.00×|834.40|1.01×|
| Square |2074.86|0.96×|837.86|1.00×|
| Hasse |1330.49|1.50×|410.74|2.04×|
| Interval |1860.67|1.08×|708.03|1.18×|
| Local |1123.20|1.78×|194.27|4.32×|
| Local + interval |990.61|2.02×|62.21|13.49×|
| All four |849.86|2.35×|47.23|17.76×|

| Field | All four cold | All four warm |
|---|---:|---:|
| QQ |2.63×|14.06×|
| GF(2) |1.90×|14.93×|
| GF(3) |2.17×|13.26×|
| GF(4) |3.66×|36.47×|
| GF(9) |1.47×|8.94×|

The degree-nine products alone dropped from 600.62 to 60.74 ms cold with
Hasse filtering. Their filtered candidate lists were empty, so warm calls
became particularly cheap. On the repeated-conic family Hasse alone was
essentially neutral. Square alone raised cold time on multiple-line examples
from 4.37 to 19.40 ms and on repeated conics from 168.34 to 209.29 ms.
The corpus is small and deliberately singularity-rich. These ratios should
not be extrapolated to arbitrary degrees, fields or smooth workloads.

## Correctness and existing tests

All 7,680 timed calls in the main comparison agreed on existence, including
the transformed pairs. Of 120 inputs, 64 produced witnesses. Every returned
witness passed independent validation. All 1,023 nonempty cubic supports
over QQ agreed with the original PPL predicate in standard coordinates.

The production tree was unchanged throughout. Existing tests did not pass.

* Sage's default package run reported failures in 16 modules, including
  279 in plane_curves.py with missing globals such as ProjectivePlaneCurve.
  The plane_curves_valued.py parser also rejected indentation in
  PlaneModel.apply_matrix. Using the plane_curves module as doctest
  environment gave 111 failures in 477 tests. Four of 13 instability examples
  failed on output formatting, three missing field suffixes in the expected
  repr and one literal sage prompt expected for a silent None result.
* The top-level spherical_stability_function.py had 32 failures. The random
  quartic experiment exited during doctest discovery.
* The only tracked test script, test_tame_assumption.sage, defines a function.
  Calling it at p=5 for one trial raised NameError for PlaneCurveOverValuedField.
  Supplying that import in the runner exposed an AttributeError for the
  missing semistable_model method. No tame-assumption trial completed.

## Recommendation

Prioritize local expansion reuse and the integer interval test. Add Hasse
filtering where many low-multiplicity singularities are expected. Keep full
factorization of the defining equation by default. A [follow-up](three.csv)
tested exactly this three-change combination with four repetitions and its
own reference. Across 1,920 calls there were no discrepancies or invalid
witnesses. Cold time fell from 1907.40 to 732.68 ms (2.60×), warm from
808.01 to 44.52 ms (18.15×). These are separate runs, so the small warm
difference from all four is inconclusive. Before production integration,
test other supported coefficient fields and larger degrees, especially the
cost of generating every mixed derivative and Singular backend availability.

## Reproduction

Run from the repository root. Omit variant arguments for the stage profile.
Exact timings will vary.

```bash
conda activate sage
export PYTHONPATH="$PWD"
bench=scripts/benchmark_instability.py
sage -python "$bench" > profile.csv
sage -python "$bench" 1 control square hasse interval local > individual.csv
sage -python "$bench" 4 control square hasse interval local local+interval square+hasse+interval+local > combined.csv
sage -python scripts/summarize_instability.py < combined.csv > medians.csv
sage -python "$bench" 4 hasse+interval+local > followup.csv
sage -python scripts/summarize_instability.py < followup.csv > three.csv
sage -python scripts/check_instability_interval.py
sage -t --nthreads=2 semistable_model scripts/test_tame_assumption.sage
sage -t --environment=semistable_model.curves.plane_curves semistable_model/curves/plane_curves.py
sage -t spherical_stability_function.py scripts/random_quartic_reduction_experiments.py
sage -c 'load("scripts/test_tame_assumption.sage"); test_tame_assumption(5,1)'
sage -c 'from semistable_model.curves.plane_curves_valued import PlaneCurveOverValuedField; load("scripts/test_tame_assumption.sage"); set_random_seed(421); test_tame_assumption(5,1)'
```
