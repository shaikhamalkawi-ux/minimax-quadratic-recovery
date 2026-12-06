#!/usr/bin/env python3
"""Independent fixed-v scalar-envelope minimization and exact variance audit.
Usage: python independent_review.py /path/to/extracted/R69F
This does not modify the baseline or its results. Requires the package dependencies.
"""
import sys, json, itertools, hashlib
from pathlib import Path
import numpy as np
root=Path(sys.argv[1]).resolve(); sys.path.insert(0,str(root/'code'))
from closed_form import closed_form, zero_premium, equality_region
from exact_fiber_oracle import read_records

def direct(a,b):
    a,b=np.asarray(a),np.asarray(b)
    e=np.abs(a+b-1); d=np.abs(a-b); A=1+e; B=1+d
    # Minimize F(v) on [0,1]. On [0,d] every term is nondecreasing.
    # On [d,1], the last term decreases and the other three are nondecreasing.
    # All candidate crossings are enumerated; clipping covers out-of-range roots.
    with np.errstate(divide='ignore'):
        v2=np.divide(1+2*d,2*(A-d),out=np.full_like(d,np.inf),where=(A>d))
    V=np.stack([np.zeros_like(d),d,np.ones_like(d),np.clip(d+np.sqrt(np.maximum(0,B*B-A*A/2)),d,1),np.clip(v2,d,1),np.clip(np.sqrt(B*B/2-d*d),d,1)])
    F=np.maximum.reduce([np.broadcast_to(A*A/2,V.shape),2*A*V-V*V,(d+V)**2,B*B-(d-V)**2])
    return F.min(axis=0)/16,np.take_along_axis(V,F.argmin(axis=0)[None,:],axis=0)[0]

def check(a,b,name):
    rr,v=direct(a,b); f,c,*_=closed_form(a,b,1.); delta=np.abs(rr-c)
    s=a+b; A=1+np.abs(s-1)
    z=np.clip(A/np.sqrt(2),np.maximum(0,np.abs(s-1)+v-1),A-v)
    u=np.where(s>=1,s-z,s+z); x=(u+v)/2; y=(u-v)/2
    U=np.stack([A*A,(1+abs(a-b))**2,(1+abs(a-b))**2])/16
    Q=np.stack([(a+b-x-y)**2,(a-b+x-y)**2,(a-b-x+y)**2])/16
    gu=np.max(np.maximum(Q,U-Q),axis=0)
    assert delta.max()<1e-12 and np.max(abs(gu-rr))<1e-12
    assert min(x.min(),y.min())>=-1e-14 and max(x.max(),y.max())<=1+1e-14
    return dict(test=name,cases=len(a),max_radius_difference=float(delta.max()),max_witness_difference=float(np.max(abs(gu-rr))),max_relative_ratio=float(np.max(rr/f)),max_additive=float(np.max(rr-f)))

N=600; a,b=np.meshgrid(np.linspace(0,1,N+1),np.linspace(0,1,N+1));tests=[check(a.ravel(),b.ravel(),'601 x 601 grid')]
a,b=np.random.default_rng(20261201).random((2,250000));tests.append(check(a,b,'seeded uniform pairs'))
d=1/(np.sqrt(10)-1);e=np.linspace(0,d,2001);tests.append(check((1+e+d)/2,(1+e-d)/2,'sharp attainment segment'))
# Exact variance comparison: the convex population variance attains its box maximum at a corner.
rows=[]
for panel,data,gs,raw in read_records(root):
    scale=10**max(0,max(-x.as_tuple().exponent for row in data for x in row));X=[]
    for row in data:
        vs=[]
        for x in row:
            n,k=x.as_integer_ratio();assert scale%k==0;vs.append(n*(scale//k))
        X.append(vs)
    for G in gs:
        g=G*scale; n=above=0; excess=0
        for row in X:
            for a,b in itertools.combinations(row,2):
                A=g+abs(a+b-g); B=g+abs(a-b)
                # Both quantities represented as integer numerators over 32*scale^2.
                vmax=max(2*(4*(a*a+b*b+x*x+y*y)-(a+b+x+y)**2) for x,y in itertools.product([0,g],repeat=2))
                midpoint=A*A+2*B*B
                n+=1;above+=midpoint>vmax;excess=max(excess,midpoint-vmax)
        rows.append(dict(panel=panel,G=G,pair_rows=n,midpoint_variance_exceeds_fiber_max=above,maximum_excess_K2=excess/(32*scale**2)))
report=dict(normalized_radius_checks=tests,total_cases=sum(t['cases'] for t in tests),variance_rows=rows,total_pair_envelope_rows=sum(r['pair_rows'] for r in rows),total_variance_violations=sum(r['midpoint_variance_exceeds_fiber_max'] for r in rows))
print(json.dumps(report,indent=2))
