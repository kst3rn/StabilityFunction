# Instability follow-up

SageMath 10.6, Debian, reference 360110c. Production sources unchanged.

**Recommendation.** Use local expansion and integer feasibility together.
On this mix, adding full Hasse filtering gave the best overall time. For
degree 30 the cheaper second-order screen performed better. Benchmark
the actual curve family before setting any degree cutoff above six.
Use squarefree preprocessing selectively. Large coefficients alone do
not predict its benefit.

## Matched comparisons

Every row below covers the same 195 inputs. Times are sums of per-input
medians in milliseconds. Speedup is reference time divided by measured
time. R is the unchanged method, − the experimental control. L reuses
the local expansion and squarefree-decomposes its binary initial form,
I replaces PPL, H uses all Hasse orders through floor(d/3).

| Switches | Cold ms | Speedup | Warm ms | Speedup |
|---|---:|---:|---:|---:|
| R |2867.79|1.00×|1074.66|1.00×|
| − |2858.45|1.00×|1057.32|1.02×|
| L |1709.18|1.68×|242.15|4.44×|
| I |2622.19|1.09×|854.50|1.26×|
| H |1986.52|1.44×|515.96|2.08×|
| LI |1536.62|1.87×|76.45|14.06×|
| LH |1437.32|2.00×|224.57|4.79×|
| IH |1816.13|1.58×|339.04|3.17×|
| LIH |1272.25|2.25×|59.62|18.03×|

[Readable breakdown by family, degree and field](breakdown.md) and
[each family × degree × field, including transformed inputs](cases.csv)
give absolute times and speedups for every switch combination and cache state.
Q denotes QQ, numeric field labels denote cardinalities. Variants LI2 and
LIA are defined below. The degree-nine family alone accounts for much
of the savings. Its filtered warm calls take only 0.056 ms in aggregate
because no candidates remain. Tiny warm times are especially noisy.

### Hasse comparison

Held L and I fixed. All filtering paths bypass derivatives entirely below
degree six. The table excludes those inputs and includes early line exits.
[Full breakdown](strategies.csv) uses LI as the baseline
(speedup = LI time / strategy time).

| Filter, 135 inputs | Cold ms | Speedup | Warm ms | Speedup |
|---|---:|---:|---:|---:|
| LI, none |1144.69|1.00×|53.86|1.00×|
| LI2, second only |1044.69|1.10×|47.11|1.14×|
| LIH, all |882.84|1.30×|36.99|1.46×|
| LIA, adaptive |923.57|1.24×|37.67|1.43×|

Every screen starts from the reduced equation and its gradient. LI2 adds
all order-two coefficients of the original polynomial, including mixed
terms. LIH adds every positive order through floor(d/3). LIA starts at
order two and adds one order at a time. Between orders it tests whether
the homogeneous ideal has dimension at most zero, i.e. no projective
points even over the algebraic closure. It stops then, otherwise computes
rational points after the final order. Order one is redundant by the product
rule on the reduced singular locus. This adaptive rule pays extra ideal
computations when high-multiplicity points survive. The final strict
multiplicity test stays in every variant, including the partial screen.

| Degree | LI cold ms | LI2 | LIH | LIA | LIH vs R cold | LIH warm ms | LIH vs R warm |
|---|---:|---:|---:|---:|---:|---:|---:|
|8|94.06|91.81|92.78|90.00|1.65×|4.721|7.45×|
|10|90.66|82.46|65.50|69.64|1.79×|0.329|32.25×|
|15|114.85|106.03|104.84|121.83|1.75×|3.740|11.44×|
|20|92.57|90.38|74.71|78.65|1.60×|0.339|31.31×|
|30|105.34|95.57|117.69|121.20|1.43×|0.506|91.29×|

### Design and cache semantics

The [original corpus](../README.md) contributes 120 inputs, including 60
seeded transformations. At each larger degree we add three sparse families
over each of QQ, GF(2), GF(3), GF(4), GF(9). For a = 3 over QQ and the
field generator elsewhere, radial is x^d + a y^(d−1) z, triple is
x^d + y^d + a y^3 z^(d−3), power is (xy + a z²)^floor(d/2) x^(d mod 2).
Specialization can change reducedness. The larger cases explore scaling
on structured examples. No general dense degree-30 singular-locus claim
follows. Timing runs shared a machine with other investigations. Three
repetitions with seeded shuffling (reference first on repetition one)
limit precision, particularly for small differences.

* Cold starts after construction of a fresh object. Warm is its next call,
  with validation outside the timed interval. Polynomial objects, rings,
  Sage internals and process state can persist. There is no process flush.
* R caches the complete factor list in _decompose and the points in
  _reduced_singular_points. Its reduced curve is temporary. An early line
  return leaves the point cache unpopulated.
* All eight combinations, LI2 and LIA cache components as a reference to
  the same object's _decompose list. The separate square variant S caches
  the block list with qualifying blocks factored, without using _decompose.
  None of these options are changed during an object's lifetime.
* The experimental candidates property caches only the final point list,
  including an empty list. Without filtering this is the reduced singular
  list. With filtering it is the surviving list. Neither the reduced
  equation, ideal, derivative polynomials nor intermediate dimensions
  are stored by the experiment. A line exit bypasses candidates.
* L shares one expansion between multiplicity and cone within a call.
  Every warm call recomputes local work for visited points. No variant
  stores multiplicities, tangent factors, matrices, transformed supports,
  intervals, PPL problems or final flags across calls in the benchmark code.
  Hence warm Hasse gains measure fewer points revisited. Warm LI gains
  measure faster repeated work.

All 12,870 grid calls agreed, including transformed pairs. 98 of 195 inputs
returned an instability. Every witness passed the [independent checks](../README.md).
Agreement cannot exclude shared false negatives.

## Squarefree decomposition

[Decomposition only](decomposition.csv) covers QQ degrees 8, 10, 15, 20
and 30 with random positive 8-, 128- and 512-bit source coefficients.
The actual_bits column gives the largest resulting coefficient length
after multiplication. Each cell represents one form, four alternating
fresh-object repetitions. Both methods reconstruct the input up to a unit
and agree on the reduced polynomial and qualifying lines. All 360
decompositions passed these checks.

| QQ family, 15 forms each | Full ms | Square ms | Speedup |
|---|---:|---:|---:|
| Dense |19.75|6.89|2.87×|
| Product of two dense forms |109.48|7.71|14.19×|
| Heavy line times dense form |39.54|140.21|0.28×|

Square won every dense and product case. At degree 30 with 512-bit
source coefficients, the product took 45.46 ms full and 1.56 ms square
(29.21×). Factoring only the blocks above d/3 can avoid splitting
a large squarefree product. For the repeated-line family square lost
every decomposition comparison. These isolated times exclude finding
singular points on dense forms.

Two additional end-to-end comparisons use four repetitions and keep
all three other switches off. S is the experimental squarefree path.
All 480 calls agreed and every witness passed validation.

* [Heavy line](heavy-line.csv) uses the same dense cofactors above.
  The line returns immediately. Cold totals rose from 39.93 to 145.36 ms.
* [Pencil](pencil.csv) uses d distinct factors x + (2^(bits−1)+i)y
  for i from 0 to d−1. All lines meet at a point of multiplicity d.
  Square won 13 of 15 cold cases, but totals rose from 9238 to 9493 ms.
  Degree 30 at 512 bits alone cost 5715 vs 6034 ms. An isolated
  factorization win does not guarantee a faster full search.

## Reproduction

Run in the repository root in an empty scratch output directory as below.
The summary script also generates totals.csv in the scratch directory.
The scripts use integer or exact field arithmetic for all mathematical
decisions. Decimal rounding is confined to timing displays.

```bash
conda activate sage
export PYTHONPATH="$PWD"
out=$(mktemp -d)
for group in small large
do
  sage -python scripts/instability_grid.py "$group" > "$out/$group.csv"
done
for group in parts line pencil
do
  sage -python scripts/instability_square.py "$group" > "$out/$group.csv"
done
(cd "$out" && sage -python "$PYTHONPATH/scripts/summarize_grid.py" small.csv large.csv parts.csv line.csv pencil.csv)
```

See the [independent test diagnosis](diagnostics.md).
