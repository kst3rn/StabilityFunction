# Existing failures on the unchanged sources

The benchmark subclass is never imported by the diagnostic runner.
The [original test commands](../README.md) include the default package
and standalone tests. The default package run reported failures in 16
modules and one parser error. The diagnostic namespace supplies package
definitions and aliases legacy imports in the test process. That run
reported 164 failed examples across 14 modules and the same parser error.
It is a diagnostic aid, not a clean test result. In particular its globals
can differ from Sage's default globals.

## Plane curves

The default 279 failures fall to 111 of 477 examples with the module as
environment. The missing ProjectivePlaneCurve, ProjectiveFlag and
PPC_TangentCone names caused many subsequent undefined variables.

| Count | Diagnosis with module environment |
|---:|---|
|80|Curve or cone representations include the field. Removing field suffixes and normalizing whitespace matched all 80 expectations.|
|11|Empty Sage prompts became literal expected output.|
|7|Interactive None produces no output.|
|4|Empty examples failed to compile.|
|3|An assignment to L expects printed output, while f.factor() and L have no expected output.|
|3|QQ examples in irreducible_components reach IntegralProjectivePlaneCurve's finite-field guard.|
|2|QQ examples in is_git_stable reach stability_field's finite-field restriction.|
|1|flags() expects one full flag and now yields two partial ones.|

For the last example (x−y)²z the line has multiplicity 2 > 3/3 and
the intersection point has multiplicity 3 > 2·3/3. Both are valid.
The generator's contract needs clarification if a full refinement was
intended. The four instability() failures are three field suffixes and
one empty prompt. **No mathematical counterexample emerged from these
111 failures.** The unsupported QQ cases do not establish the asserted
mathematical outcomes.

## Other modules

* **Imports and examples.** The default run could not resolve bare
  admissible_functions, component_graphs, genus3_reduction_types and
  parametric_optimization imports. Use package-qualified imports and
  explicit setup in examples. In the diagnostic environment the building
  example at line 87 lacks x and its next nine expressions cascade.
  PlaneModel.apply_matrix has inconsistent indentation before “This method
  defines a left action.” This blocks parsing before any example runs.
* **Skipped prerequisites.** In stable_reduction_of_quartics.py the
  assignment to SR is tagged long time. Default runs see Sage's symbolic
  ring instead. With --long the computation and git_extension passed.
  The two remaining differences are the extra thickness 1/4 in tail_data
  and key order in the JSON record. Likewise cusp_resolution.py line 98
  skips the assignment needed by the next four examples.
* **Equivalent local fields.** In the first cusp example the actual
  polynomial g differs from the expected f. Exact Mac Lane calculations
  give one place with ramification 8 and residue degree 1 for each.
  At a root u of f, normalized by v(2)=1, v(g(u))=213/8 exceeds
  2v(g′(u))=45/2. Hensel's lemma gives a root of g in the completion
  defined by f. Both local degrees are eight, hence the completed fields
  are isomorphic. This does not assert global number field isomorphism.
  Other differences include missing expected thickness 1/2 and punctuation.
* **Output changes.** Graph text adds detail or embeds an expected comment.
  The local maxima in parametric_optimization.py are the same four pairs
  in reverse order. Check the ordering contract. Empty prompts, whitespace
  and exception formatting also affect transformations, stability_function,
  linear_valuations, finite_schemes, approximate_factors and extension_search.
* **Implementation or backend failures.** In integral_plane_curves.py,
  v.zeros() raises an AttributeError inside Sage's maximal-order code.
  This remains unresolved. Branch.center() explicitly raises
  NotImplementedError as documented, with a malformed traceback expectation.
  The random quartic experiment parses the doctest runner's arguments
  and exits. In spherical_stability_function.py, six angle calls insert
  lists into a set and twelve apartment examples invoke the outer class
  with the wrong signature.
* **Mathematical convention.** The spherical examples mix min(weight)
  and max(−weight). For support containing all degree-two monomials at
  (2,−1,−1), the minimum is −2/√6 and the implemented negative minimum
  is +2/√6. These are opposite signs, not a rounding issue. The evaluate
  implementation and some examples use the latter. Resolve the intended
  convention before editing either the formula or the tests.

## Tame regression

The tracked script defines a test without invoking it. Direct invocation
lacks PlaneCurveOverValuedField. Supplying the import exposes the removed
semistable_model method. The special fiber also lacks is_stable. The
diagnostic probe separately calls git_semistable_model and is_git_stable
and uses a Sage integer for divisibility. At p=5, seed 421, the first smooth
quartic gave a stable special fiber and ramification index 6, prime to 5.
This single trial cannot establish the conjecture. The original script
remains broken and its default 1,000 trials were not run.

## Additional commands

```bash
conda activate sage
export PYTHONPATH="$PWD"
PYTHONPATH="$PWD/scripts:$PWD" sage -t --environment=curve_doctest_env --nthreads=2 --timeout=120 semistable_model
sage -t --long --timeout=180 semistable_model/curves/stable_reduction_of_quartics.py
sage -c 'load("scripts/diagnose_curve_tests.sage")'
```
