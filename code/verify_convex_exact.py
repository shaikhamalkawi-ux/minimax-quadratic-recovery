#!/usr/bin/env python3
"""Exact primal/dual certificate for the convex-hull center, fixed R69G model.
All data and grid certificates use Python integers and rational arithmetic.
The certificate is finite verification of the continuum argument, not a proof by sampling.
"""
import argparse, itertools, json
from fractions import Fraction as F
from pathlib import Path
from exact_fiber_oracle import read_records, predicate

def verify(a,b,g):
    e=abs(a+b-g); d=abs(a-b); A=g+e; B=g+d
    A2=A*A; B2=B*B; d2=d*d; e2=e*e; g2=g*g
    r0=F(max(A2,B2),2)
    r=max(r0,F(g*(g+2*e)*(g+2*d),2*(g+e)))
    # Exact primal witness using four actual support points. A continuous
    # equal-coordinate completion combines the two diagonal support points,
    # as shown in the manuscript, so three suffice for the continuum.
    q=max(F(d2),B2-r); m=(q-d2)/g2
    p=max(m*e2,A2-r); high=(1-m)*A2+m*e2
    assert 0<=m<=1 and m*e2<=p<=high
    weight_far=(p-m*e2)/A2
    weights=[1-m-weight_far,weight_far,m/2,m/2]
    assert min(weights)>=0 and sum(weights)==1
    s=a+b; far=2*g if s<=g else 0
    # Coordinates are unsquared contrast sums in integer units.
    support=[(F(s,2),F(s,2)),(F(far,2),F(far,2)),(0,g),(g,0)]
    z=[F(0),F(0),F(0)]
    for w,(x,y) in zip(weights,support):
        assert 0<=x<=g and 0<=y<=g
        v=((s-x-y)**2,(a-b+x-y)**2,(a-b-x+y)**2)
        for i in range(3): z[i]+=w*v[i]
    assert z==[p,q,q]
    U=(A2,B2,B2)
    assert max(max(v,u-v) for v,u in zip(z,U))==r
    # Supporting half-space for every point of the original image:
    # g*p+(g+2e)*(q-d^2)<=g*A^2, where q is mean of outputs 2 and 3.
    # All smaller caps fail either the coordinate range bound or this plane.
    if r>r0:
        assert g*(A2-r)+(g+2*e)*(B2-r-d2)==g*A2
    else:
        assert r==r0
    assert r0<=r and 27*r<=32*r0
    assert (27*r==32*r0)==(2*e==g and 2*d==g)
    eq=r==r0; ceq=predicate(a,b,g)
    assert not ceq or eq
    return eq,ceq,27*r==32*r0

def main():
    p=argparse.ArgumentParser();p.add_argument('--out',type=Path,required=True);p.add_argument('--grid',type=int,default=400);args=p.parse_args()
    root=Path(__file__).resolve().parents[1]; rows=[]; raw_cells=0
    for label,data,gs,n in read_records(root):
        raw_cells+=n; scale=10**max(0,max(-v.as_tuple().exponent for row in data for v in row));
        values=[]
        for row in data:
            vr=[]
            for v in row:
                n,d=v.as_integer_ratio();assert scale%d==0;vr.append(n*(scale//d))
            values.append(vr)
        for G in gs:
            g=G*scale;counts=[0,0,0,0,0]
            for row in values:
                assert all(0<=v<=g for v in row)
                for a,b in itertools.combinations(row,2):
                    eq,ceq,att=verify(a,b,g)
                    for i,c in enumerate([1,eq,ceq,eq and not ceq,att]): counts[i]+=c
            rows.append(dict(run=label,G=G,pairs=counts[0],mixed_zero=counts[1],single_zero=counts[2],mixed_zero_single_positive=counts[3],mixed_sharp_attainments=counts[4]))
    N=args.grid; grid=[0,0,0,0,0]
    for a,b in itertools.product(range(N+1),repeat=2):
        eq,ceq,att=verify(a,b,N)
        for i,c in enumerate([1,eq,ceq,eq and not ceq,att]):grid[i]+=c
    total={k:sum(r[k] for r in rows) for k in rows[0] if k not in ('run','G')}
    assert [total[k] for k in ('pairs','mixed_zero','single_zero','mixed_zero_single_positive')]==[133836,123553,97015,26538]
    assert grid[4]==4
    result=dict(status='PASS',scope='Exact rational primal witness, active lower bound, sharp cap and equality-locus checks. Four explicit support completions in the certificate; continuum proof gives three. Finite audits do not establish priority or instrument accuracy.',raw_xlsx_decimal_cells=raw_cells,recorded=total,grid=dict(points=grid[0],mixed_zero=grid[1],single_zero=grid[2],mixed_zero_single_positive=grid[3],mixed_sharp_attainments=grid[4]),exact_primal_certificates=total['pairs']+grid[0],exact_lower_bound_certificates=total['pairs']+grid[0],exact_sharp_cap_and_attainment_checks=total['pairs']+grid[0],by_run=rows)
    args.out.parent.mkdir(parents=True,exist_ok=True);args.out.write_text(json.dumps(result,indent=2)+'\n');print(json.dumps({k:v for k,v in result.items() if k!='by_run'},indent=2))
if __name__=='__main__':main()
