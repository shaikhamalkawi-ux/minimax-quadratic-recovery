"""Exact tolerance feasibility for four interval-valued balanced contrasts.

Run: python interval_recovery.py --demo
Or:  python interval_recovery.py --input example_intervals.json --bits 40

All input intervals and squared-output budgets are exact rationals. Use strings
for decimal inputs. Python floats are deliberately rejected. The returned radius
bracket uses exact arithmetic; displayed decimal values are only approximations.
The sharp 32/27 and 9/5 ratios for two exact readings are NOT asserted here.
No third-party packages are required.
"""

from __future__ import annotations

import argparse
from decimal import Decimal, localcontext
from fractions import Fraction
from itertools import combinations, product
import json
from pathlib import Path
from typing import Iterable

H = ((1, 1, -1, -1), (1, -1, 1, -1), (1, -1, -1, 1))
AXES = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
for _i, _j in combinations(range(3), 2):
    for _s in (1, -1):
        _n = [0, 0, 0]
        _n[_i], _n[_j] = 1, _s
        AXES.append(tuple(_n))


def rational(value) -> Fraction:
    """Preserve explicitly supplied rational/decimal values, rejecting floats."""
    if isinstance(value, bool) or isinstance(value, float):
        raise TypeError("Use integers, Fraction, Decimal, or decimal/fraction strings.")
    if not isinstance(value, (int, str, Fraction, Decimal)):
        raise TypeError(f"Unsupported rational input: {type(value).__name__}")
    return Fraction(value)


def validated_box(intervals: Iterable) -> tuple:
    box = tuple(tuple(rational(v) for v in pair) for pair in intervals)
    if len(box) != 4 or any(len(pair) != 2 for pair in box):
        raise ValueError("Exactly four [lower, upper] intervals are required.")
    if any(lo > hi for lo, hi in box):
        raise ValueError("Each lower endpoint must be no larger than its upper endpoint.")
    return box


def _sign(x) -> int:
    return (x > 0) - (x < 0)


def _one_root_sign(c, k, a) -> int:
    """Sign of c + k sqrt(a), using rational arithmetic only, a >= 0."""
    if a < 0:
        raise ValueError("Negative radicand.")
    if not k or not a:
        return _sign(c)
    if not c:
        return _sign(k)
    if _sign(c) == _sign(k):
        return _sign(c)
    return _sign(c) * _sign(c * c - k * k * a)


def root_sum_sign(constant, terms) -> int:
    """Exact sign of a rational plus at most two signed square roots."""
    c = rational(constant)
    terms = [(rational(k), rational(a)) for k, a in terms]
    if any(a < 0 for _, a in terms):
        raise ValueError("Negative radicand.")
    terms = [(k, a) for k, a in terms if k and a]
    if not terms:
        return _sign(c)
    if len(terms) == 1:
        return _one_root_sign(c, *terms[0])
    if len(terms) != 2:
        raise ValueError("The nine-axis test requires at most two radical terms.")
    (k, a), (ell, b) = terms
    sx, sy = _one_root_sign(c, k, a), _sign(ell)
    if sx == 0:
        return sy
    if sx == sy:
        return sx
    # X and Y have opposite signs. Compare X^2 and Y^2 without losing signs.
    diff = _one_root_sign(c*c + k*k*a - ell*ell*b, 2*c*k, a)
    return sx * diff


def _linear_range(coeffs, box):
    lo = sum(c * pair[0 if c >= 0 else 1] for c, pair in zip(coeffs, box))
    hi = sum(c * pair[1 if c >= 0 else 0] for c, pair in zip(coeffs, box))
    return lo, hi


def component_ranges(intervals):
    """Exact lower/upper ranges of Q_i=(H_i t)^2/16, in output units."""
    box = validated_box(intervals)
    ranges = []
    for row in H:
        lo, hi = _linear_range(row, box)
        minimum = Fraction(0) if lo <= 0 <= hi else min(lo*lo, hi*hi) / 16
        maximum = max(lo*lo, hi*hi) / 16
        ranges.append((minimum, maximum))
    return tuple(ranges)


def free_radius(intervals) -> Fraction:
    return max(hi - lo for lo, hi in component_ranges(intervals)) / 2


def _feasibility(box, ranges, radius):
    """Internal exact test. Return the first feasible sign branch, or None."""
    if radius < 0 or any(hi - lo > 2*radius for lo, hi in ranges):
        return None
    alpha2 = [16 * max(Fraction(0), hi - radius) for lo, hi in ranges]
    beta2 = [16 * (lo + radius) for lo, hi in ranges]
    # Exact interval projections of Z=H K onto the nine fixed axes.
    projections = []
    for n in AXES:
        coeffs = [sum(n[i] * H[i][j] for i in range(3)) for j in range(4)]
        projections.append(_linear_range(coeffs, box))
    for signs in product((1, -1), repeat=3):
        lower = [(1, alpha2[i]) if signs[i] == 1 else (-1, beta2[i]) for i in range(3)]
        upper = [(1, beta2[i]) if signs[i] == 1 else (-1, alpha2[i]) for i in range(3)]
        for n, (zlo, zhi) in zip(AXES, projections):
            rect_lo, rect_hi = [], []
            for i, coeff in enumerate(n):
                if not coeff:
                    continue
                low = lower[i] if coeff > 0 else upper[i]
                high = upper[i] if coeff > 0 else lower[i]
                rect_lo.append((coeff * low[0], low[1]))
                rect_hi.append((coeff * high[0], high[1]))
            # Projection overlap: min(C) <= max(Z) and max(C) >= min(Z).
            if root_sum_sign(zhi, [(-k, a) for k, a in rect_lo]) < 0:
                break
            if root_sum_sign(-zlo, rect_hi) < 0:
                break
        else:
            return signs
    return None


def feasible_signs(intervals, radius):
    """Return an admissible sign branch iff a single-state report meets radius."""
    box = validated_box(intervals)
    return _feasibility(box, component_ranges(box), rational(radius))


def feasible(intervals, radius) -> bool:
    return feasible_signs(intervals, radius) is not None


def radius_bracket(intervals, bits=40):
    """Certified [lower, upper] bracket after at most `bits` exact bisections.

    Unless the free radius is attainable, the lower endpoint is infeasible and
    the upper endpoint is feasible. Width <= free_radius / 2**bits. The maximum
    component spread is a universal feasible initial upper bound.
    """
    if isinstance(bits, bool) or not isinstance(bits, int) or bits < 0:
        raise ValueError("bits must be a nonnegative integer.")
    box = validated_box(intervals)
    ranges = component_ranges(box)
    lo = max(hi - low for low, hi in ranges) / 2
    if _feasibility(box, ranges, lo) is not None:
        return lo, lo
    hi = 2*lo
    for _ in range(bits):
        mid = (lo + hi)/2
        if _feasibility(box, ranges, mid) is None:
            lo = mid
        else:
            hi = mid
    return lo, hi


def _decimal_display(value):
    with localcontext() as ctx:
        ctx.prec = 18
        return str(Decimal(value.numerator) / Decimal(value.denominator))


def report(intervals, bits=40, radius=None):
    box = validated_box(intervals)
    lo, hi = radius_bracket(box, bits)
    result = {
        "intervals": [[str(a), str(b)] for a, b in box],
        "component_ranges": [[str(a), str(b)] for a, b in component_ranges(box)],
        "free_radius_exact": str(free_radius(box)),
        "single_state_radius_lower_exact": str(lo),
        "single_state_radius_upper_exact": str(hi),
        "bracket_width_exact": str(hi-lo),
        "decimal_display_only": [_decimal_display(lo), _decimal_display(hi)],
        "method": "exact rational comparisons of at most two square roots",
        "scope": "four intervals; three balanced squared contrasts; maximum-norm loss",
    }
    if radius is not None:
        r = rational(radius)
        result["requested_radius_exact"] = str(r)
        result["feasible_signs"] = feasible_signs(box, r)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--demo", action="store_true")
    source.add_argument("--input", type=Path, help="JSON with an intervals array and optional radius")
    parser.add_argument("--bits", type=int, default=40)
    args = parser.parse_args()
    data = {"intervals": [["0", "1"]]*4, "radius": "3/16"} if args.demo else json.loads(args.input.read_text())
    print(json.dumps(report(data["intervals"], args.bits, data.get("radius")), indent=2))


if __name__ == "__main__":
    main()
