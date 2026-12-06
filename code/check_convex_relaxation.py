"""R69G fixed model: relative center in conv(S), not random expected loss.
Reads original source members from the unchanged R69G package.
"""
import csv, hashlib, io, itertools, json, zipfile, sys
from decimal import Decimal
from pathlib import Path
import numpy as np
import pandas as pd
import openpyxl
from scipy.optimize import linprog

HERE=Path(__file__).resolve().parent
P=Path(sys.argv[1]) if len(sys.argv)>1 else HERE.parent/'101_Neclos_R69G_Final_Mathematical_Referee_Revision_Package.zip'
OUT=Path(sys.argv[2]) if len(sys.argv)>2 else HERE
OUT.mkdir(parents=True,exist_ok=True)
with zipfile.ZipFile(P) as z:
    assert z.testzip() is None
    manifest=z.read('SHA256SUMS').decode().splitlines()
    for line in manifest:
        h,n=line.split(maxsplit=1);assert hashlib.sha256(z.read(n.strip().lstrip('*').removeprefix('./'))).hexdigest()==h
    src={n:z.read(n) for n in z.namelist() if n.startswith('source/')}
    old_code=z.read('code/closed_form.py')
ns={};exec(old_code,ns);closed_form=ns['closed_form'];zero_premium=ns['zero_premium']
sha=lambda b:hashlib.sha256(b).hexdigest()
W=src['source/1.Thermocouple Measurements.xlsx']
H=next(v for k,v in src.items() if k.startswith('source/Temperature and velocity'))
R=next(v for k,v in src.items() if k.startswith('source/Copper-slag'))
assert [sha(v) for v in (W,H,R)]==['6fdf00d4a3e17e6da2b212a52e2e11d71af7dc5f7764a5f80d84473a85887597','0111e02f6114463e0b45a7d5d86c40f271e5718ad5116c743b50dd54c271561d','9ecd4ca3e4188f46451c38322da35e8d133568623fe963e6f70f3cccd3ac4e3c']

def radii(a,b,G=1.):
    a,b=np.broadcast_arrays(np.asarray(a,float)/G,np.asarray(b,float)/G)
    e=np.abs(a+b-1);d=np.abs(a-b);A=1+e;B=1+d
    r0=np.maximum(A*A,B*B)/2
    rm=np.maximum(r0,(1+2*e)*(1+2*d)/(2+2*e))
    return r0,rm

def exact_flags(a,b,g):
    """Original finite decimals -> exact integers on a common denominator."""
    e=abs(a+b-g);d=abs(a-b);A=g+e;B=g+d
    return g*(g+2*e)*(g+2*d)<=(g+e)*max(A*A,B*B)

def witness(a,b):
    e=np.abs(a+b-1);d=np.abs(a-b);A=1+e;B=1+d
    f,r=radii(a,b); m=np.maximum(0.,1+2*d-r)
    low=m*e*e;high=A*A-(1+2*e)*m
    first=np.maximum(low,A*A-r)
    assert np.all(first<=np.minimum(high,r)+1e-12)
    # Construct via mixing the two opposite corners, with equal weights m/2,
    # and an equal-missing-coordinate completion of weight 1-m.
    t=np.divide(first-low,1-m,out=np.zeros_like(m),where=m<1)
    root=np.sqrt(np.maximum(t,0))
    u=a+b+np.where(a+b<=1,root,-root)
    assert np.all((u>=-1e-12)&(u<=2+1e-12))
    actual=np.stack([(1-m)*(a+b-u)**2+m*e*e,d*d+m,d*d+m],axis=-1)
    extrema=np.stack([A*A,B*B,B*B],axis=-1)
    return float(np.max(np.abs(np.max(np.maximum(actual,extrema-actual),axis=-1)-r)))

w=openpyxl.load_workbook(io.BytesIO(W),read_only=True,data_only=True); cols=[dict(list(s.values)[1:]) for s in w]; times=sorted(set.intersection(*(set(c) for c in cols)))
sets=[('GeoTES','GeoTES',[[c[t] for c in cols] for t in times])]
for raw,fam in ((H,'horizontal'),(R,'radial')):
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        assert z.testzip() is None
        for name in sorted(z.namelist()):
            if not name.endswith('.csv'):continue
            if fam=='horizontal':
                p=pd.read_csv(io.BytesIO(z.read(name)),dtype=str); names=[f'$T_{i}$' for i in range(1,8)]; run=Path(name).stem
            else:
                p=pd.read_csv(io.BytesIO(z.read(name)),encoding='latin1',skiprows=2,dtype=str); names=[f'T_{i} [ºC]' for i in range(1,7)];run='R4'
            sets.append((fam,run,p[names].values.tolist()))
assert [len(r) for _,_,r in sets]==[445,221,301,293,403,2667]
rows=[];pool={};maxwit=0.
for fam,run,rr in sets:
    dec=[[Decimal(str(v)) for v in x] for x in rr]; k=10**max(0,max(-v.as_tuple().exponent for row in dec for v in row)); I=np.array([[int(v*k) for v in row] for row in dec],dtype=object); X=np.array(rr,float)
    for G in ([700] if fam=='GeoTES' else [700,560 if fam=='horizontal' else 300]):
        assert ((X>=0)&(X<=G)).all(); cts=[0,0,0,0]; maxm=0.;maxc=0.
        for i,j in itertools.combinations(range(X.shape[1]),2):
            a,b=X[:,i],X[:,j];f,m=radii(a,b,G);rf,rc,*_=closed_form(a,b,G);rc=rc*16/G**2
            assert np.max(abs(f-rf*16/G**2))<1e-13
            exact_m=np.array([exact_flags(x,y,G*k) for x,y in zip(I[:,i],I[:,j])]);exact_c=np.array([zero_premium(int(x),int(y),G*k) for x,y in zip(I[:,i],I[:,j])]);
            assert np.all(exact_m==np.isclose(m,f,rtol=0,atol=1e-12));assert np.all(~exact_c|exact_m)
            assert np.all((f<=m+1e-12)&(m<=rc+1e-12)&(m<=32/27*f+1e-12));maxwit=max(maxwit,witness(a/G,b/G));
            cts=np.add(cts,[len(a),int(exact_m.sum()),int(exact_c.sum()),int((exact_m&~exact_c).sum())]);maxm=max(maxm,float(np.max(m/f-1)));maxc=max(maxc,float(np.max(rc/f-1)))
        rows.append(dict(family=fam,run=run,G=G,pairs=int(cts[0]),mixed_zero=int(cts[1]),single_zero=int(cts[2]),mixed_zero_single_positive=int(cts[3]),max_mixed_premium=maxm,max_single_premium=maxc))
        p=pool.setdefault((fam,G),[0,0,0,0,0.,0.]);p[:4]=np.add(p[:4],cts).tolist();p[4]=max(p[4],maxm);p[5]=max(p[5],maxc)
assert sum(r['pairs'] for r in rows)==133836 and sum(r['single_zero'] for r in rows)==97015
pd.DataFrame(rows).to_csv(OUT/'recorded_by_run.csv',index=False)
pd.DataFrame([dict(family=f,G=g,pairs=int(p[0]),mixed_zero=int(p[1]),single_zero=int(p[2]),mixed_zero_single_positive=int(p[3]),max_mixed_premium=p[4],max_single_premium=p[5]) for (f,g),p in pool.items()]).to_csv(OUT/'recorded_pooled.csv',index=False)
# All 401 x 401 normalized rational grid observations. Compare to single-state implementation.
N=400;a,b=np.meshgrid(np.arange(N+1),np.arange(N+1));af=a.ravel()/N;bf=b.ravel()/N;f,m=radii(af,bf);rf,rc,*_=closed_form(af,bf,1);rc*=16
assert np.all(m<=rc+1e-12);assert np.all(m/f<=32/27+1e-12)
assert np.all(np.array([exact_flags(int(x),int(y),N) for x,y in zip(a.ravel(),b.ravel())])==np.isclose(f,m,rtol=0,atol=1e-12))
maxwit=max(maxwit,witness(af,bf)); assert maxwit<1e-12
# Independent LP in the convex hull of 31x31 sampled completions plus x=y=(a+b)/2.
# The candidate points are not selected based on the minimax formula.
g=np.linspace(0,1,31);x,y=np.meshgrid(g,g);xy=np.stack([x.ravel(),y.ravel()],axis=1);rng=np.random.default_rng(20261201)
points=np.concatenate([np.array(list(itertools.product(np.linspace(0,1,17),repeat=2))),rng.uniform(0,1,(200,2))],axis=0);lp_gap=0.
for aa,bb in points:
    p=np.vstack([xy,[(aa+bb)/2,(aa+bb)/2]]);xx,yy=p.T
    Q=np.stack([(aa+bb-xx-yy)**2,(aa-bb+xx-yy)**2,(aa-bb-xx+yy)**2])
    A=1+abs(aa+bb-1);B=1+abs(aa-bb);U=np.array([A*A,B*B,B*B]); n=Q.shape[1]
    # min r, weights nonnegative sum 1; Q weights <= r and >= U-r.
    prob=linprog(np.r_[np.zeros(n),1.],A_ub=np.vstack([np.c_[Q,-np.ones(3)],np.c_[-Q,-np.ones(3)]]),b_ub=np.r_[np.zeros(3),-U],A_eq=np.r_[np.ones(n),0.][None,:],b_eq=[1.],bounds=(0,None),method='highs')
    assert prob.success;_,pred=radii(aa,bb);lp_gap=max(lp_gap,abs(prob.fun-float(pred)))
assert lp_gap<1e-8
report={'baseline_sha256':sha(P.read_bytes()),'manifest_checks':len(manifest),'source_hashes':[sha(v) for v in (W,H,R)],'pair_envelope_rows':sum(r['pairs'] for r in rows),'mixed_zero':sum(r['mixed_zero'] for r in rows),'single_zero':sum(r['single_zero'] for r in rows),'mixed_zero_single_positive':sum(r['mixed_zero_single_positive'] for r in rows),'grid_points':len(af),'grid_max_mixed_ratio':float(np.max(m/f)),'grid_attainment_points':int(np.sum(np.isclose(m/f,32/27,rtol=0,atol=1e-12))),'max_witness_error_scaled':maxwit,'independent_lp_cases':len(points),'max_lp_discrepancy_scaled':lp_gap,'scope':'Convex average of admissible indicator vectors. No stochastic law, no expected-loss randomized decision, no field-performance claim.'}
(OUT/'audit.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2));print(pd.read_csv(OUT/'recorded_pooled.csv').to_string(index=False))
