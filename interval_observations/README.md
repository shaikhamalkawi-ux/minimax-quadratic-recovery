# Exact recovery with four interval observations

This companion implements single-state tolerance feasibility for the three
balanced squared contrasts `Q(t) = ((H t)_1^2, (H t)_2^2, (H t)_3^2)/16`, where

```text
H = [[ 1,  1, -1, -1],
     [ 1, -1,  1, -1],
     [ 1, -1, -1,  1]]
```

All four readings have finite, nonempty independent intervals. A singleton
interval fixes an exact observation; a nonzero interval may describe a bounded
missing reading or an observation with a declared deterministic error bound.
The possible truth and the permitted reported state use the same interval box.
A consistent state need not equal the unknown physical state.

The mathematical criterion is Theorem 3 of the accompanying manuscript;
Supplement S14 provides its proof, including degenerate intervals, and the
reconstruction argument. Corollary 1 gives the analytical mixed-radius family
described below. The standard zonotope facet construction is credited in the
manuscript; the nine directions are a specialization to this contrast map.

## Run exact decisions and certified radius brackets

The production module uses only the Python standard library:

```bash
python interval_observations/interval_recovery.py --demo
python interval_observations/interval_recovery.py \
  --input interval_observations/example_intervals.json --bits 40
```

The JSON input has four `[lower, upper]` pairs and an optional `radius` in
squared-output units. Supply decimal or fractional strings, such as `"0.1"`
or `"1/10"`, to preserve exact rational values. Integers are also accepted.
Binary floating inputs are rejected. An example including a requested radius:

```json
{
  "intervals": [["0", "1"], ["0", "1"], ["0", "1"], ["0", "1"]],
  "radius": "3/16"
}
```

The result reports exact component ranges, the unrestricted radius, a rational
lower/upper bracket for the single-state radius, and a feasible sign branch
when the requested tolerance passes. Decimal displays are rounded strings;
the rational fields are the certificate. For the full unit cube, the free
radius is `1/8` and the single-state radius is `3/16`.

From Python, import `feasible`, `feasible_signs`, `free_radius`, or
`radius_bracket` from `interval_recovery`. The criterion checks at most eight
signed boxes against nine fixed projection directions. Projection overlap
reduces to signs of a rational plus at most two signed square roots; all sign
decisions use rational arithmetic with sign checks before squaring.

For a fixed box, feasible tolerances form a closed ray. Exact bisection starts
from `[R_f, 2 R_f]`. If the lower endpoint passes, both returned endpoints equal
`R_f`; otherwise the lower endpoint is infeasible, the upper is feasible, and
the width after `bits` iterations is at most `R_f / 2**bits`. The output is a
radius bracket, not a symbolic closed formula for every interval box. The
module does not compute an exact state witness; the supplement gives its
linear-feasibility and scalar-shift reconstruction.

## Independent verification

Install the verification dependencies separately, then run:

```bash
python -m pip install -r interval_observations/requirements-verification.txt
python interval_observations/verify_interval_recovery.py --out interval_validation.json
python interval_observations/verify_mixed_noise_family.py
```

The recorded environment is Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0 and
SymPy 1.14.0. `validation.json` records:

- 528 comparisons with independent linear programs in the original four
  readings, including all 16 exact-or-interval masks: no disagreement.
- 164 symbolic radical-sign comparisons, including cancellation.
- 42 comparisons with the original closed formula over all six two-reading
  masks, including certified bracket endpoint checks.
- 48 exact scale, common-translation and permutation checks.
- Feasibility at `3/16` and infeasibility at `3/16 - 10^-50` for the full unit
  cube, plus point boxes and invalid-input checks.

The linear-program comparisons and state residuals use floating point.
These are finite software checks. Correctness over all admissible inputs
rests on the mathematical proof, not on the number of tests.

## Exact mixed premium for one interval-valued observation

For `K_delta = {0} x [(1/2-delta)G, (1/2+delta)G] x [0,G]^2`, with `G>0`
and `0 <= delta <= 1/2`, the analytical radii are

```text
R_f   = G^2 (3/2 + delta)^2 / 32
R_mix = G^2 (1 + 2 delta) / 12
R_mix / R_f = 8 (1 + 2 delta) / (3 (3/2 + delta)^2).
```

The ratio rises strictly from `32/27` to `4/3`. With
`c = 1/2 - delta`, an optimal mixture assigns equal weights to the states
`G*(0,c,1,1)`, `G*(0,1-c,1,0)`, and `G*(0,1-c,0,1)`.
Its output center is unique, and all three states are necessary throughout
the family. The full supporting-face proof is in the submitted supplement.
`verify_mixed_noise_family.py` checks eight fixed half-widths by an independent
finite-grid convex-combination linear program; the grid includes every vertex.
The saved `mixed_noise_family_lp_audit.json` is numerical verification of the
attainment construction, not a proof of the continuum lower bound.

## Scope

The `32/27`, `9/5` and `G^2/16` sharp claims from the two-exact-reading common
box are not asserted for arbitrary intervals. The explicit family above
already disproves transfer of `32/27` for any positive half-width at that
extremal observation. The arbitrary-box mixed radius and a sharp arbitrary-box
single-state ratio are not supplied here.

The target retains four effective readings and three contrasts. Exact transfer
to four disjoint weighted block averages is proved separately in Supplement
S15; overlapping aggregates or additional correlations require further work.
The existing browser application continues to implement its original
two-exact-reading common-box model. Data/source rights and software reuse
terms remain those stated in the repository README.
