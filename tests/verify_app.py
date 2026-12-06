#!/usr/bin/env python3
"""Compare browser model with frozen EP5/EP7 Python implementation and independent oracle.
This is a finite implementation check, not a new continuum proof or experiment.
"""
import argparse, json, math, random, subprocess, sys
from pathlib import Path
from decimal import Decimal
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'code'))
from closed_form import closed_form, closed_witness, zero_premium
from exact_fiber_oracle import feasible
from mixed_realized_replay import mixed
S=1000000

def i(x):return int(Decimal(str(x))*S)

def independent_polygon(a,b,cap,px,py):
    # Direct clipping in (x,y), independent of the (u,v) rectangle-edge algorithm.
    # Numerical comparator at ordinary scales, not a rigorous interval proof.
    from itertools import product
    U=[(1+abs(a+b-1))**2,(1+abs(a-b))**2,(1+abs(a-b))**2]
    coeffs=[(-1.,-1.,a+b),(1.,-1.,a-b),(-1.,1.,a-b)]
    best=math.inf
    def clip(poly,dx,dy,h):
        if not poly:return []
        out=[]
        for p,q in zip(poly,poly[1:]+poly[:1]):
            fp=dx*p[0]+dy*p[1]-h; fq=dx*q[0]+dy*q[1]-h
            ip=fp<=1e-12;iq=fq<=1e-12
            if ip:out.append(p)
            if ip!=iq and fp!=fq:
                t=fp/(fp-fq);out.append((p[0]+t*(q[0]-p[0]),p[1]+t*(q[1]-p[1])))
        return out
    for signs in product([-1,1],repeat=3):
        poly=[(0.,0.),(1.,0.),(1.,1.),(0.,1.)];bounds=[]
        for s,(dx,dy,c),u in zip(signs,coeffs,U):
            l=math.sqrt(max(0,u-cap));h=math.sqrt(cap)
            bounds.extend([(s*dx,s*dy,h-s*c),(-s*dx,-s*dy,-l+s*c)])
        for dx,dy,h in bounds:poly=clip(poly,dx,dy,h)
        if not poly:continue
        if 0<=px<=1 and 0<=py<=1 and all(dx*px+dy*py<=h+1e-12 for dx,dy,h in bounds):return 0.
        for p,q in zip(poly,poly[1:]+poly[:1]):
            dx=q[0]-p[0];dy=q[1]-p[1];norm=dx*dx+dy*dy
            t=max(0,min(1,((px-p[0])*dx+(py-p[1])*dy)/norm)) if norm else 0
            best=min(best,(p[0]+t*dx-px)**2+(p[1]+t*dy-py)**2)
    return best

def main():
    parser=argparse.ArgumentParser();parser.add_argument('--out',type=Path,required=True);args=parser.parse_args()
    # 101x101 normalized observation grid, plus fixed-seed translated and unequal-scale examples.
    rows=[dict(low=0,high=100,a=a,b=b,eps=900,px=25,py=25) for a in range(101) for b in range(101)]
    rng=random.Random(121); varied=[]
    for _ in range(1000):
        g=rng.randint(1,500);lo=rng.randint(-100,100);a=lo+rng.randint(0,g);b=lo+rng.randint(0,g)
        eps=round(rng.uniform(0,g*g/4),6);px=lo+rng.randint(-g,2*g);py=lo+rng.randint(-g,2*g)
        varied.append(dict(low=lo,high=lo+g,a=a,b=b,eps=eps,px=px,py=py))
    cases=[dict(low=0,high=100,a=0,b=50,eps=900,px=25,py=25),dict(low=0,high=100,a=15,b=55,eps=1168.75,px=55,py=5),dict(low=0,high=100,a=0,b=0,eps=1250,px=0,py=0),dict(low=-20,high=80,a=-20,b=30,eps=900,px=5,py=5),dict(low=0,high=1,a=0,b=0,eps=.125,px=1,py=1),dict(low=0,high=1,a=0,b=1,eps=.1875,px=.5,py=.5),dict(low=0,high=1,a=.5,b=.5,eps=0,px=.5,py=.5)]
    rows+=varied+cases
    results=json.loads(subprocess.run(['node',str(ROOT/'tests/evaluate.js')],input=json.dumps(rows),text=True,capture_output=True,check=True).stdout)
    maxrad=maxw=maxmix=maxproj=0.;nproj=0;missing=0;exact_checks=0
    for row,res in zip(rows,results):
        L=row['low'];G=row['high']-L;a=row['a']-L;b=row['b']-L;eps=row['eps'];scale=G*G/16
        aN,bN=a/G,b/G;A=1+abs(aN+bN-1);B=1+abs(aN-bN);U=np.array([A*A,B*B,B*B])*scale
        rf,rc,*_=closed_form(a,b,G);z,rm,_=mixed(np.array([a]),np.array([b]),G)
        maxrad=max(maxrad,float(np.max(np.abs(np.array(res['radii'])-[rf,rm[0],rc]))/scale))
        maxmix=max(maxmix,float(np.max(np.abs(np.array(res['centers'][1])-z[0]))/scale))
        for radius,center in zip(res['radii'],res['centers']):
            c=np.array(center);maxw=max(maxw,abs(float(np.max(np.maximum(c,U-c)))-radius)/scale)
        # Rebuild the convex-average witness from its explicit states and the signed contrasts.
        def Q(x,y):return np.array([(a+b-x-y)**2,(a-b+x-y)**2,(a-b-x+y)**2])/16
        rebuilt=sum((w['weight']*Q(w['x']-L,w['y']-L) for w in res['support']),np.zeros(3))
        maxw=max(maxw,float(np.max(np.abs(rebuilt-res['centers'][1]))/scale));assert abs(sum(w['weight'] for w in res['support'])-1)<1e-14
        assert all(L-1e-10<=x<=L+G+1e-10 for x in res['consistent'])
        aI,bI,gI=i(a),i(b),i(G);e=abs(aI+bI-gI);d=abs(aI-bI);A2=(gI+e)**2;B2=(gI+d)**2;U_I=(A2,B2,B2);M=max(U_I);cap=16*i(eps)*S
        f=2*cap>=M;m=f and 2*(gI+e)*cap>=gI*(gI+2*e)*(gI+2*d)
        c=feasible(aI,bI,gI,[max(0,x-cap) for x in U_I],[cap]*3)
        assert res['exact']==dict(free=f,mixed=m,single=c,mixedEqual=gI*(gI+2*e)*(gI+2*d)<=(gI+e)*M,singleEqual=zero_premium(str(a),str(b),str(G)))
        exact_checks+=5
        assert res['projectCandidates']<=40
        if c:
            if res['projection'] is None:missing+=1
            else:
                p=res['projection'];assert p['cap']<=eps+2e-10*max(scale,eps)
                assert L-1e-10<=p['x']<=L+G+1e-10 and L-1e-10<=p['y']<=L+G+1e-10
    for row,res in zip(rows[-(len(varied)+len(cases)):],results[-(len(varied)+len(cases)):]):
        if res['exact']['single']:
            L=row['low'];G=row['high']-L
            p=independent_polygon((row['a']-L)/G,(row['b']-L)/G,row['eps']*16/G**2,(row['px']-L)/G,(row['py']-L)/G)
            assert math.isfinite(p) and res['projection'] is not None
            maxproj=max(maxproj,abs(res['projection']['distance']/G**2-p));nproj+=1
    assert maxrad<1e-11 and maxmix<1e-11 and maxw<1e-11 and maxproj<1e-9 and missing==0
    assert results[-len(cases)]['exact']['mixed'] and not results[-len(cases)]['exact']['single']
    assert abs(results[-len(cases)+1]['projection']['x']-70)<1e-8 and abs(results[-len(cases)+1]['projection']['y'])<1e-8 and abs(results[-len(cases)+1]['projection']['distance']-250)<1e-7
    print(json.dumps(out:=dict(status='PASS',scope='Finite browser implementation parity only; no new mathematical or field-validation claim',observation_cases=len(rows),exact_class_and_equality_checks=exact_checks,independent_polygon_projection_cases=nproj,max_radius_gap_normalized=maxrad,max_mixed_center_gap_normalized=maxmix,max_witness_gap_normalized=maxw,max_projection_objective_gap_normalized=maxproj,missing_numerical_witnesses=missing,example_consistency_cost=results[-len(cases)],example_minimum_change=results[-len(cases)+1]),indent=2));args.out.write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':main()
