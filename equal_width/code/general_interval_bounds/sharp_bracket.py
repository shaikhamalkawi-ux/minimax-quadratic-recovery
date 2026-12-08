"""Certified rational radius brackets using the proved sharp universal upper bound."""
from fractions import Fraction as F
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'interval_observations'))
from interval_recovery import validated_box,component_ranges,_feasibility

def sharp_radius_bracket(intervals,bits=40):
    if isinstance(bits,bool) or not isinstance(bits,int) or bits<0:raise ValueError('bits must be a nonnegative integer')
    box=validated_box(intervals);ranges=component_ranges(box)
    lo=max(h-l for l,h in ranges)/2
    if _feasibility(box,ranges,lo) is not None:return lo,lo
    hi=F(9,5)*lo
    if _feasibility(box,ranges,hi) is None:raise ArithmeticError('Sharp upper endpoint failed; no certificate returned')
    for _ in range(bits):
        mid=(lo+hi)/2
        if _feasibility(box,ranges,mid) is None:lo=mid
        else:hi=mid
    return lo,hi
