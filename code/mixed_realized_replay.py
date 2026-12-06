#!/usr/bin/env python3
"""Frozen R69H hull-center witness, evaluated only after the witness is selected."""
import argparse, hashlib, itertools, json
from pathlib import Path
import numpy as np
import pandas as pd
from exact_fiber_oracle import read_records
from closed_form import closed_form, closed_witness

ROOT=Path(__file__).resolve().parents[1]
METHODS=['mean','free','mixed','consistent']
EXPECTED={'1.Thermocouple Measurements.xlsx':'6fdf00d4a3e17e6da2b212a52e2e11d71af7dc5f7764a5f80d84473a85887597','Temperature and velocity time series of a horizontal flow Packed-Bed Thermal Energy Storage System.zip':'0111e02f6114463e0b45a7d5d86c40f271e5718ad5116c743b50dd54c271561d','Copper-slag packed-bed TES - temperature measureme.zip':'9ecd4ca3e4188f46451c38322da35e8d133568623fe963e6f70f3cccd3ac4e3c'}
def Q(a,b,x,y):
    return np.column_stack(((a+b-x-y)**2,(a-b+x-y)**2,(a-b-x+y)**2))/16

def mixed(a,b,G):
    s=(a+b)/G; delta=(a-b)/G; d=abs(delta); e=abs(s-1); A=1+e; B=1+d
    rf=np.maximum(A*A,B*B)/2
    r=np.maximum(rf,(1+2*e)*(1+2*d)/(2+2*e))
    m=np.maximum(0,1+2*d-r); q=d*d+m; p=np.maximum(m*e*e,A*A-r)
    assert np.all((m>=0)&(m<=1+2e-15))
    # Three actual support completions: two fixed corners and one equal pair.
    h=np.zeros_like(m); nondegenerate=(1-m)>0
    h[nondegenerate]=np.sqrt(np.maximum(0,(p[nondegenerate]-m[nondegenerate]*e[nondegenerate]**2)/(1-m[nondegenerate])))
    u=np.where(s<=1,s+h,s-h)
    assert np.all((u>=-1e-12)&(u<=2+1e-12))
    t=np.clip(u/2,0,1)*G
    z=np.column_stack((p,q,q))*(G*G/16)
    rebuilt=(1-m[:,None])*Q(a,b,t,t)+(m[:,None]/2)*(Q(a,b,np.zeros_like(a),np.full_like(a,G))+Q(a,b,np.full_like(a,G),np.zeros_like(a)))
    witness_gap=float(np.max(abs(z-rebuilt)))
    assert witness_gap<1e-7
    return z,r*(G*G/16),witness_gap

def stats(v):
    err=v[:,:4]; gu=v[:,4:]; result={'mask_cases':len(v)}
    for j,n in enumerate(METHODS):
        result['median_actual_'+n]=float(np.median(err[:,j]));result['max_guarantee_'+n]=float(np.max(gu[:,j]))
    return result

def main():
    p=argparse.ArgumentParser();p.add_argument('out',type=Path);args=p.parse_args();args.out.mkdir(parents=True,exist_ok=True)
    for n,h in EXPECTED.items():assert hashlib.sha256((ROOT/'source'/n).read_bytes()).hexdigest()==h
    rows=[];pool={}; pair_checks=0; actual_checks=0; max_witness_gap=0.;max_radius_gap=0.;max_order_violation=0.;max_actual_excess=0.;raw_cells=0
    for run,raw,gs,nraw in read_records(ROOT):
        raw_cells+=nraw;X=np.array(raw,float);n,k=X.shape;family='GeoTES' if run=='GeoTES' else ('radial' if run=='R4' else 'horizontal')
        for G in gs:
            cache={};values=[];assert ((0<=X)&(X<=G)).all()
            for ij in itertools.combinations(range(k),2):
                a,b=X[:,ij].T
                U=np.column_stack((np.maximum(a+b,2*G-a-b)**2,(G+abs(a-b))**2,(G+abs(a-b))**2))/16
                rf,rc,*_=closed_form(a,b,G);x,y=closed_witness(a,b,G)
                z_mix,rm,wgap=mixed(a,b,G)
                z=[Q(a,b,(a+b)/2,(a+b)/2),U/2,z_mix,Q(a,b,x,y)]
                caps=np.column_stack([np.maximum(v,U-v).max(1) for v in z]);gap=float(np.max(abs(caps[:,2]-rm)));assert gap<1e-7
                order=float(max(0,np.max(rf-rm),np.max(rm-rc)));assert order<1e-7
                assert np.all(abs(caps[:,1]-rf)<1e-7) and np.all(abs(caps[:,3]-rc)<1e-7)
                max_witness_gap=max(max_witness_gap,wgap);max_radius_gap=max(max_radius_gap,gap);max_order_violation=max(max_order_violation,order)
                pair_checks+=n;cache[ij]=(z,caps)
            for quartet in itertools.combinations(range(k),4):
                for ij in itertools.combinations(quartet,2):
                    kl=tuple(v for v in quartet if v not in ij);truth=Q(*X[:,ij+kl].T);z,caps=cache[ij]
                    err=np.column_stack([abs(v-truth).max(1) for v in z]);ex=float(np.max(err-caps));max_actual_excess=max(max_actual_excess,ex)
                    assert ex<1e-7;actual_checks+=err.size
                    values.append(np.column_stack((err,caps)))
            v=np.concatenate(values);rows.append(dict(family=family,run=run,G_C=G,**stats(v)));pool.setdefault((family,G),[]).append(v)
    pooled=[dict(family=f,G_C=G,**stats(np.concatenate(v))) for (f,G),v in pool.items()]
    inherited=pd.read_csv(ROOT/'results/raw_replay_pooled.csv');compare=0;max_inherited_gap=0.
    for r in pooled:
        t=inherited[(inherited.family==r['family'])&(inherited.G_C==r['G_C'])].iloc[0]
        for a,b in [('mask_cases','mask_cases'),('median_actual_mean','median_actual_mean'),('median_actual_free','median_actual_free'),('median_actual_consistent','median_actual_consistent_closed'),('max_guarantee_mean','max_guarantee_mean'),('max_guarantee_free','max_guarantee_free'),('max_guarantee_consistent','max_guarantee_consistent')]:
            gap=abs(r[a]-t[b]);assert gap<1e-7,(a,gap);compare+=1;max_inherited_gap=max(max_inherited_gap,gap)
    assert pair_checks==133836 and sum(r['mask_cases'] for r in pooled)==994290 and actual_checks==3977160 and raw_cells==1782
    pd.DataFrame(rows).to_csv(args.out/'mixed_realized_by_run.csv',index=False)
    pd.DataFrame(pooled).to_csv(args.out/'mixed_realized_pooled.csv',index=False)
    audit=dict(status='PASS',scope='Retrospective fixed hull witness; no truth-based selection; dependent repeated masks/boxes; no engineering deployment claim.',pair_envelope_witness_checks=pair_checks,quartet_mask_envelope_cases=994290,actual_error_bound_checks=actual_checks,raw_xlsx_decimal_cell_checks=raw_cells,inherited_pooled_checks=compare,max_inherited_gap_K2=max_inherited_gap,max_three_support_reconstruction_gap_K2=max_witness_gap,max_hull_radius_gap_K2=max_radius_gap,max_radius_order_violation_K2=max_order_violation,max_actual_error_excess_K2=max_actual_excess)
    (args.out/'mixed_realized_audit.json').write_text(json.dumps(audit,indent=2)+'\n');print(json.dumps(audit,indent=2));print(pd.DataFrame(pooled).to_string(index=False))
if __name__=='__main__':main()
