"""Independent finite-support LP audit of the exact interval-noise corollary.

The analytic proof supplies the global lower bound. This script verifies its
attaining mixture and compares its radius with an LP over a deterministic input
grid containing all box vertices. The grid LP alone is not a proof over the
continuum. No measured data or additional scientific experiment is involved.
"""
from fractions import Fraction as F
from itertools import product
import json
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

H = np.array([[1,1,-1,-1],[1,-1,1,-1],[1,-1,-1,1]], dtype=float)
deltas = [F(0), F(1,100), F(1,20), F(1,10), F(1,4), F(2,5), F(49,100), F(1,2)]
results = []
for delta in deltas:
    c, A = F(1,2)-delta, F(3,2)+delta
    values_b = np.unique(np.linspace(float(c), float(1-c), 7))
    points = np.array([[0,b,x,y] for b,x,y in product(values_b,np.linspace(0,1,7),np.linspace(0,1,7))])
    outputs = (points @ H.T)**2/16
    M = float(A*A/16)
    support = np.array([[0,float(c),1,1],
                        [0,float(1-c),1,0],
                        [0,float(1-c),0,1]])
    attaining_outputs = (support @ H.T)**2/16
    center = attaining_outputs.mean(axis=0)
    rmix_expected = (1+2*delta)/12
    rf_expected = A*A/32
    actual_radius = max(float(np.max(center)),float(np.max(M-center)))
    assert abs(actual_radius-float(rmix_expected))<1e-13

    count = len(outputs)
    inequalities = np.vstack([
        np.column_stack([outputs.T, -np.ones(3)]),
        np.column_stack([-outputs.T, -np.ones(3)])
    ])
    objective = np.r_[np.zeros(count),1.]
    solved = linprog(objective, A_ub=inequalities,
                     b_ub=np.r_[np.zeros(3),-np.full(3,M)],
                     A_eq=np.array([np.r_[np.ones(count),0.]]), b_eq=[1.],
                     bounds=[(0,None)]*(count+1),method='highs')
    assert solved.success,solved.message
    assert abs(solved.fun-float(rmix_expected))<1e-10
    lp_center = outputs.T@solved.x[:-1]
    assert np.max(np.abs(lp_center-center))<1e-10
    active = np.flatnonzero(solved.x[:-1]>1e-9)
    # Only the three analytically specified maximum-sum states may carry weight.
    assert len(active)==3,(str(delta),points[active],solved.x[active])
    assert np.max(np.abs(solved.x[active]-1/3))<1e-9
    results.append({
        'delta_exact':str(delta),
        'grid_state_count':count,
        'free_radius_exact':str(rf_expected),
        'mixed_radius_exact':str(rmix_expected),
        'mixed_to_free_exact':str(rmix_expected/rf_expected),
        'linear_program_radius':solved.fun,
        'positive_support_count':int(len(active)),
        'status':'PASS'
    })

target=Path(__file__).with_name('mixed_noise_family_lp_audit.json')
target.write_text(json.dumps({
    'description':'Deterministic finite-grid LP validation; global correctness follows from proof.',
    'cases':results
},indent=2)+'\n')
print('PASS:',len(results),'interval-noise cases; each LP radius, unique center and three equal weights match the theorem.')
print('Audit written to',target)
