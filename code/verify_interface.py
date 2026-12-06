#!/usr/bin/env python3
"""Rational public equality API vs independent signed rectangle oracle and scale tests."""
import itertools, json, sys
from pathlib import Path
from fractions import Fraction
from decimal import Decimal
from math import isfinite
import numpy as np
from closed_form import zero_premium,zero_premium_approx,closed_form,closed_witness,equality_region
from exact_fiber_oracle import predicate,read_records,check
root=Path(__file__).resolve().parents[1]
# All raw decimals checked against the independent integer predicate previously
# checked by the exact rectangle oracle; also re-test public API against the oracle on grid.
rows=0;eq=0;grid=0
for panel,data,gs,_ in read_records(root):
    for G in gs:
        for row in data:
            for a,b in itertools.combinations(row,2):
                fa,fb=Fraction(a),Fraction(b)
                from math import lcm
                k=lcm(fa.denominator,fb.denominator)
                z=zero_premium(a,b,G); expected=predicate(int(fa*k),int(fb*k),G*k)
                assert z==expected
                rows+=1;eq+=z
assert rows==133836 and eq==97015
N=100
for a in range(N+1):
    for b in range(N+1):
        assert zero_premium(Fraction(a,N),Fraction(b,N),1)==check(a,b,N)
        grid+=1
# Exact scale tests include widths outside the floating implementation's supported range.
scales=[Fraction(10)**k for k in [-400,-160,-150,-100,-12,-3,0,3,12,100,150,160,400]]
examples=[(Fraction(a,20),Fraction(b,20)) for a in range(21) for b in range(21)]
scale_checks=0
for a,b in examples:
    expected=zero_premium(a,b,1)
    for g in scales:
        assert zero_premium(a*g,b*g,g)==expected;scale_checks+=1
# Floating witness/radius parity on valid scales, including prior failure G=.001.
float_scales=[1e-150,1e-100,1e-12,.001,1.,700.,1e12,1e100,1e150]
a,b=np.meshgrid(np.linspace(0,1,21),np.linspace(0,1,21));f0,c0,*_=closed_form(a,b,1.)
floating_checks=0
for g in float_scales:
    f,c,*_=closed_form(a*g,b*g,g);x,y=closed_witness(a*g,b*g,g)
    assert np.allclose(f/(g*g),f0,atol=1e-14,rtol=1e-13)
    assert np.allclose(c/(g*g),c0,atol=1e-14,rtol=1e-13)
    X,Y=x/g,y/g;A=1+abs(a+b-1);B=1+abs(a-b);U=np.stack([A*A,B*B,B*B])/16
    Q=np.stack([(a+b-X-Y)**2,(a-b+X-Y)**2,(a-b-X+Y)**2])/16
    assert np.allclose(np.maximum(Q,U-Q).max(axis=0),c0,atol=1e-13,rtol=1e-13)
    assert not zero_premium_approx(g/2,g/2,g)
    floating_checks+=a.size
assert zero_premium(0,0,0) and zero_premium_approx(0,0,0) and not zero_premium(.0005,.0005,.001)
assert zero_premium('0.001','0.001','0.001') and zero_premium(Decimal('0.001'),Decimal('0.001'),Decimal('0.001'))
negative=0
for args in [(0,1,0),(-1,0,1),(0,2,1),(0,0,-1),(float('nan'),0,1),(0,0,float('inf'))]:
    for fn in [zero_premium,closed_form]:
        try:fn(*args)
        except (ValueError,OverflowError):negative+=1
        else:raise AssertionError((fn,args))
for g in [1e-151,1e151,1e-300,1e300]:
    for fn in [closed_form,closed_witness]:
        try:fn(0,0,g)
        except ValueError:negative+=1
        else:raise AssertionError((fn,g))
report=dict(status='PASS',raw_rational_rows=rows,raw_equal_rows=eq,exact_rectangle_grid_checks=grid,rational_scale_checks=scale_checks,floating_radius_and_witness_scale_cases=floating_checks,invalid_or_unsupported_scale_rejections=negative,small_scale_bug_closed=True,zero_box_equality=True,scope='Exact scalar rational classifier; floating radii/witnesses are approximate and width-limited')
print(json.dumps(report,indent=2))
