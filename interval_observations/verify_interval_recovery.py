"""Independent finite validation of interval_recovery.py (not a proof).

Run from this directory: python verify_interval_recovery.py --out validation.json
Requires NumPy, SciPy and SymPy. Exact decisions are checked against an independent
linear program in the ORIGINAL four readings, not against the nine-axis formula.
"""
from __future__ import annotations
import argparse
from fractions import Fraction as F
from itertools import product, combinations
import json
from pathlib import Path
import platform
import random
import sys
import numpy as np
import scipy
from scipy.optimize import linprog
import sympy as sp
from interval_recovery import feasible, free_radius, radius_bracket, root_sum_sign, report

CONTRASTS = np.array([[1., 1., -1., -1.], [1., -1., 1., -1.], [1., -1., -1., 1.]])

def original_space_lp(box, radius):
    """Brute-force signed branches using independent box corners for envelopes."""
    corners = np.array(list(product(*[(float(a), float(b)) for a,b in box])))
    signed = corners @ CONTRASTS.T
    l, h = signed.min(axis=0), signed.max(axis=0)
    qlo = np.where((l <= 0) & (h >= 0), 0., np.minimum(l*l, h*h))/16
    qhi = np.maximum(l*l, h*h)/16
    r = float(radius)
    lower2, upper2 = 16*np.maximum(0., qhi-r), 16*(qlo+r)
    if (upper2 < lower2-1e-12).any() or r < 0:
        return False, None
    lower, upper = np.sqrt(lower2), np.sqrt(np.maximum(0.,upper2))
    for signs in product((1.,-1.),repeat=3):
        signs = np.array(signs)
        bandlo = np.where(signs>0,lower,-upper)
        bandhi = np.where(signs>0,upper,-lower)
        sol=linprog(np.zeros(4),A_ub=np.vstack([CONTRASTS,-CONTRASTS]),
                    b_ub=np.r_[bandhi,-bandlo],bounds=[(float(a),float(b)) for a,b in box],
                    method='highs',options={'primal_feasibility_tolerance':1e-9,
                                            'dual_feasibility_tolerance':1e-9})
        if sol.success:
            return True, sol.x
        if sol.status != 2:
            raise RuntimeError(f'LP did not establish infeasibility: {sol.message}')
    return False, None

def baseline_radius(a,b):
    """EP5 closed formula, independent of interval geometry, in output units."""
    d,e=abs(a-b),abs(a+b-1.)
    A,B=1.+e,1.+d
    M,L=max(A,B),A-d
    D=abs(A*A-B*B)
    r0=M*M/2
    rx=M*M-L*L if L*L<D or L==0 else A*A-((L*L+A*A-B*B)/(2*L))**2
    rs=max(r0,1+2*d)
    ro=max(r0,4*d,(d+np.sqrt(B*B/2-d*d))**2,rx)
    return min(rs,ro)/16

def run():
    rng=random.Random(12320261207)
    lp_cases=[]
    for _ in range(240):
        box=[]
        for j in range(4):
            lo=F(rng.randint(-25,25),10)
            width=F(0) if rng.randrange(4)==0 else F(rng.randint(1,25),10)
            box.append((lo,lo+width))
        rf=free_radius(box)
        for multiplier in [F(1),F(rng.randint(101,199),100)]:
            lp_cases.append((box,rf*multiplier))
    # All 16 exact/missing masks; fixed, explicit values and distinct intervals.
    for mask in product((False,True),repeat=4):
        box=[]
        for j,fixed in enumerate(mask):
            a=F(j-1,5)
            box.append((a,a if fixed else a+F(j+2,5)))
        for multiplier in [F(1),F(5,4),F(2)]:
            lp_cases.append((box,free_radius(box)*multiplier))
    mismatches=[]
    witness_max_violation=0.
    for idx,(box,r) in enumerate(lp_cases):
        actual=feasible(box,r)
        expected,state=original_space_lp(box,r)
        if actual != expected:
            mismatches.append(idx)
        if state is not None:
            corners=np.array(list(product(*[(float(a),float(b)) for a,b in box])))
            sq=(corners@CONTRASTS.T)**2/16
            signed=corners@CONTRASTS.T
            lo,hi=signed.min(0),signed.max(0)
            qmin=np.where((lo<=0)&(hi>=0),0,np.minimum(lo*lo,hi*hi))/16
            qmax=sq.max(0)
            q=(CONTRASTS@state)**2/16
            cap=max(np.max(q-qmin),np.max(qmax-q))
            witness_max_violation=max(witness_max_violation,cap-float(r))
    assert not mismatches, mismatches

    # Independent symbolic signs, including cancellations and zero radicands.
    root_cases=[(0,[(1,F(2)),(-1,F(2))]),(-1,[(1,F(4)),(-1,F(1))]),
                (1,[(1,F(0)),(-1,F(1))]),(0,[(1,F(0)),(-1,F(0))])]
    for _ in range(160):
        root_cases.append((F(rng.randint(-10,10),rng.randint(1,5)),
                           [(rng.choice([-2,-1,1,2]),F(rng.randint(0,20),rng.randint(1,5))) for i in range(2)]))
    for c,terms in root_cases:
        expr=sp.Rational(c.numerator,c.denominator) if isinstance(c,F) else sp.Integer(c)
        for k,a in terms:
            expr+=k*sp.sqrt(sp.Rational(a.numerator,a.denominator))
        sign=int(sp.sign(sp.simplify(expr)))
        assert root_sum_sign(c,terms)==sign,(c,terms,expr)

    # Old closed solution recovered on every 2-of-4 mask.
    baseline_count=0
    max_formula_discrepancy=0.
    observations=[(F(0),F(0)),(F(0),F(1)),(F(0),F(1,2)),(F(1,2),F(1,2)),
                  (F(3,20),F(11,20)),(F(1,5),F(4,5)),(F(1),F(1))]
    for a,b in observations:
        expected=baseline_radius(float(a),float(b))
        for i,j in combinations(range(4),2):
            box=[(F(0),F(1)) for _ in range(4)]
            box[i],box[j]=(a,a),(b,b)
            lo,hi=radius_bracket(box,35)
            discrepancy=max(float(lo)-expected,expected-float(hi),0.)
            max_formula_discrepancy=max(max_formula_discrepancy,discrepancy)
            assert discrepancy<3e-15,(box,lo,hi,expected)
            assert feasible(box,hi)
            if lo<hi:
                assert not feasible(box,lo)
            assert hi-lo<=free_radius(box)/2**35
            baseline_count+=1

    cube=[(F(0),F(1))]*4
    assert feasible(cube,F(3,16))
    assert not feasible(cube,F(3,16)-F(1,10**50))
    assert not feasible(cube,F(1,8))
    # Zero-width and nonzero component minima.
    assert radius_bracket([(F(1),F(1)),(F(3),F(3)),(F(-2),F(-2)),(F(5),F(5))])==(F(0),F(0))

    # Exact invariance under a common translation, scales and permutations.
    invariance_count=0
    for box,r in lp_cases[:12]:
        expected=feasible(box,r)
        for scale in [F(10**40),F(1,10**40),F(7,3)]:
            shifted=[(scale*a+17,scale*b+17) for a,b in box]
            assert feasible(shifted,scale*scale*r)==expected
            invariance_count+=1
        assert feasible(box[::-1],r)==expected
        invariance_count+=1

    invalid_cases=[lambda: feasible([[0,1]]*3,0),lambda: feasible([[1,0]]*4,0),
                   lambda: feasible([[0.0,1.0]]*4,0),lambda: radius_bracket(cube,-1)]
    for fn in invalid_cases:
        try: fn()
        except (ValueError,TypeError): pass
        else: raise AssertionError('Expected invalid input to be rejected')
    return {
        'status':'PASS','seed':12320261207,'independent_original_space_LP_cases':len(lp_cases),
        'LP_disagreements':len(mismatches),'LP_witness_max_cap_excess':witness_max_violation,
        'symbolic_radical_sign_cases':len(root_cases),'baseline_closed_formula_all_masks_cases':baseline_count,
        'maximum_baseline_formula_bracket_discrepancy':max_formula_discrepancy,
        'exact_scale_translation_permutation_cases':invariance_count,
        'full_cube_boundary_gap_test':'infeasible at 3/16 - 10^-50; feasible at 3/16',
        'invalid_input_rejections':len(invalid_cases),
        'versions':{'python':platform.python_version(),'numpy':np.__version__,'scipy':scipy.__version__,'sympy':sp.__version__},
        'limits':'Finite software checks only. The theorem proves continuum equivalence; LP and displayed witnesses use floating point.',
        'illustrative_cases':[
            report([[0,1]]*4,35,'3/16'),
            report([['1/10','1/5'],['3/5','7/10'],['0','9/10'],['-1/5','4/5']],35),
            report([[0,0],['1/2','1/2'],[0,1],[0,1]],35)
        ]
    }

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out',type=Path,default=Path('validation.json'))
    args=parser.parse_args()
    result=run()
    args.out.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:v for k,v in result.items() if k!='illustrative_cases'},indent=2))
