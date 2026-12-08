#!/usr/bin/env python3
"""R124 sharp-bound falsification and fixed-protocol decision benchmark."""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
os.environ.setdefault('OMP_NUM_THREADS','1')
import csv,json,math,platform,random,sys,time
from itertools import product
from fractions import Fraction as F
from pathlib import Path
import numpy as np, scipy
from scipy.optimize import linprog
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'interval_observations'))
from interval_recovery import feasible,free_radius,radius_bracket,component_ranges
H=np.array([[1,1,-1,-1],[1,-1,1,-1],[1,-1,-1,1]],dtype=float)
N=np.array([(1,0,0),(0,1,0),(0,0,1),(1,1,0),(1,-1,0),(1,0,1),(1,0,-1),(0,1,1),(0,1,-1)],dtype=float)
SIG=np.array(list(product((1.,-1.),repeat=3)))
NH=np.abs(N@H); AN=np.abs(N)
TOL=1e-9

def normalized(box,r):
    # Exact centering/scaling avoids loss of narrow intervals under common offset.
    c=[(a+b)/2 for a,b in box]; rho=[(b-a)/2 for a,b in box]
    mu=[sum(int(H[i,j])*c[j] for j in range(4)) for i in range(3)]
    scale=max(sum(rho),max(abs(x) for x in mu)) or F(1)
    m=np.array([float(x/scale) for x in mu]); w=np.array([float(x/scale) for x in rho]); rs=float(r/scale**2)*16
    l,h=m-w.sum(),m+w.sum()
    qlo=np.where((l<=0)&(h>=0),0,np.minimum(l*l,h*h));qhi=np.maximum(l*l,h*h)
    if rs<0 or np.any(qhi-qlo>2*rs+TOL):return None
    a=np.sqrt(np.maximum(qhi-rs,0));b=np.sqrt(np.maximum(qlo+rs,0))
    return m,w,a,b,rs,qlo,qhi

def direct_lp(box,r):
    dat=normalized(box,r)
    if dat is None:return False,0,None
    mu,w,a,b,rs,qlo,qhi=dat
    for j,s in enumerate(SIG,1):
        L=np.where(s>0,a,-b);U=np.where(s>0,b,-a)
        sol=linprog(np.zeros(4),A_ub=np.vstack((H,-H)),b_ub=np.r_[U-mu,mu-L],bounds=list(zip(-w,w)),method='highs',options={'primal_feasibility_tolerance':TOL,'dual_feasibility_tolerance':TOL})
        if sol.success:
            q=(mu+H@sol.x)**2
            excess=float(max(np.max(q-qlo),np.max(qhi-q))-rs)
            return True,j,excess
        if sol.status!=2: raise RuntimeError(f'Unexpected LP termination {sol.status}: {sol.message}')
    return False,8,None

def float_nine(box,r):
    dat=normalized(box,r)
    if dat is None:return False
    mu,w,a,b,*_=dat
    p=NH@w+AN@((b-a)/2)
    for s in SIG:
        if np.all(np.abs(N@(s*(a+b)/2-mu))<=p+TOL):return True
    return False

def construct(mu,rho):
    c=[sum(F(int(H[i,j]))*mu[i] for i in range(3))/4 for j in range(4)]
    return tuple((a-b,a+b) for a,b in zip(c,rho))

def bound_audit(rng):
    n=0; zeros=0; max_offset=F(0)
    for mask in product((0,1),repeat=4):
        for k in range(256):
            # Oversample near critical center; include large offsets, zeros, and asymmetry.
            rr=[F(rng.randint(1,100),100) if bit else F(0) for bit in mask]; s=sum(rr)
            if s:rr=[x/s for x in rr]
            M=[F(0),F(1,100),F(1,3),F(462475,10**6),F(462476,10**6),F(1,2),F(1),F(10),F(10**6)][k%9]
            mu=[M*rng.choice([-1,1])]+[M*F(rng.randint(-100,100),100) for _ in range(2)];rng.shuffle(mu)
            box=construct(mu,rr); rf=free_radius(box)
            assert feasible(box,F(9,5)*rf),(mask,k,box,rf)
            n+=1;zeros+=rf==0;max_offset=max(max_offset,max(abs(x) for x in mu))
    # Independent explicit segment approaching sharp M=(1+sqrt(10))/9.
    rows=[]
    for digits in (2,3,4,6,8,10,12):
        # rational truncated expansion computed from exact integer sqrt
        m=F((10**digits+math.isqrt(10*10**(2*digits)))//9,10**digits)
        box=construct([m,m,F(0)],[F(0),F(1),F(0),F(0)])
        rf=free_radius(box); lo,hi=radius_bracket(box,52)
        assert hi<=F(9,5)*rf+rf/2**52
        rows.append({'m':str(m),'box':[[str(a),str(b)] for a,b in box],'lower_ratio':str(lo/rf),'upper_ratio':str(hi/rf),'lower_float':float(lo/rf),'upper_float':float(hi/rf)})
    assert rows[-1]['lower_float']>1.7999999999
    return {'exact_upper_bound_cases':n,'zero_radius_cases':zeros,'maximum_normalized_offset':str(max_offset),'disagreements':0,'near_attainment':rows}

def main():
    out=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).parent/'output';out.mkdir(parents=True,exist_ok=True)
    rng=random.Random(12420261208); cases=[]
    for mask in product((0,1),repeat=4):
        for k in range(12):
            box=[]
            for bit in mask:
                a=F(rng.randint(-20,20),10);w=F(rng.randint(1,20),10) if bit else F(0);box.append((a,a+w))
            rf=free_radius(box)
            for mult in (F(1),F(5,4),F(9,5)):cases.append((f'{"".join(map(str,mask))}-{k}-{mult}',tuple(box),rf*mult))
    methods={'exact_nine':feasible,'direct_lp':direct_lp,'float_nine':float_nine}
    for name,fn in methods.items():
        for _,b,r in cases[::96]:fn(b,r)
    timings={k:[[] for _ in cases] for k in methods}; result={};totals={k:[] for k in methods}
    for rep in range(3):
        order=list(methods);order=order[rep:]+order[:rep]
        for name in order:
            fn=methods[name];start=time.perf_counter_ns(); vals=[]
            for i,(_,b,r) in enumerate(cases):
                t=time.perf_counter_ns();v=fn(b,r);timings[name][i].append((time.perf_counter_ns()-t)/1e6);vals.append(v)
            totals[name].append((time.perf_counter_ns()-start)/1e9)
            if name in result:assert vals==result[name]
            result[name]=vals
    rows=[]
    for i,(id,b,r) in enumerate(cases):
        exact=result['exact_nine'][i];lp,branches,ex=result['direct_lp'][i];flt=result['float_nine'][i]
        rows.append({'id':id,'box':json.dumps([[str(a),str(b)] for a,b in b]),'radius':str(r),'exact':exact,'lp':lp,'float_nine':flt,'lp_branches':branches,'lp_scaled_cap_excess':ex,**{k+'_median_ms':float(np.median(v[i])) for k,v in timings.items()}})
    with (out/'ordinary_queries.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
    stress=[]; cube=tuple([(F(0),F(1))]*4)
    for exp,sgn in [(0,0)]+[(e,s) for e in [4,8,10,12,20,50] for s in [-1,1]]:
        r=F(3,16)+(sgn*F(1,10**exp) if sgn else 0);x=feasible(cube,r); lp,j,exc=direct_lp(cube,r); fl=float_nine(cube,r)
        assert x==(sgn>=0)
        stress.append({'exponent':exp,'direction':sgn,'radius':str(r),'exact':x,'lp':lp,'float_nine':fl,'lp_scaled_cap_excess':exc,'lp_branches':j})
    perf={k:{'median_ms':float(np.median([r[k+'_median_ms'] for r in rows])),'p95_ms':float(np.percentile([r[k+'_median_ms'] for r in rows],95)),'total_seconds_per_round':totals[k]} for k in methods}
    audit={'seed':12420261208,'environment':{'python':platform.python_version(),'numpy':np.__version__,'scipy':scipy.__version__,'platform':platform.platform(),'cpu':platform.processor() or next((x.split(':',1)[1].strip() for x in Path('/proc/cpuinfo').read_text().splitlines() if x.startswith('model name')),'unknown')},'ordinary_queries':len(rows),'exact_pass':sum(r['exact'] for r in rows),'exact_fail':sum(not r['exact'] for r in rows),'lp_disagreements':sum(r['lp']!=r['exact'] for r in rows),'float_nine_disagreements':sum(r['float_nine']!=r['exact'] for r in rows),'lp_max_normalized_squared_cap_excess':max([0.]+[r['lp_scaled_cap_excess'] for r in rows if r['lp_scaled_cap_excess'] is not None]),'performance':perf,'stress':stress,'lp_stress_disagreements':sum(r['lp']!=r['exact'] for r in stress),'float_nine_stress_disagreements':sum(r['float_nine']!=r['exact'] for r in stress),'bound_audit':bound_audit(rng),'limits':'Constructed rational decision problems; not independent physical experiments. Timing is environment dependent. Float comparisons use stated tolerance; exact certificate is mathematical, not a statistical result.'}
    (out/'benchmark.json').write_text(json.dumps(audit,indent=2)+'\n');print(json.dumps({k:v for k,v in audit.items() if k not in ('stress','bound_audit')},indent=2));print('Bound audit:',audit['bound_audit']['exact_upper_bound_cases'],'cases; near-extremal lower ratio:',audit['bound_audit']['near_attainment'][-1]['lower_float'])
if __name__=='__main__':main()
