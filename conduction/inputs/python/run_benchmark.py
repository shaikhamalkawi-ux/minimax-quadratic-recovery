"""Dimensionless conduction benchmark; independent numerical and analytic references.
Not calibrated TES/CFD, and not a new theorem. Uses locked R121 closed_form.py.
"""
from pathlib import Path
import csv, json, hashlib, itertools, sys, platform, argparse
import numpy as np
import scipy
from scipy.fft import dst, idst
from scipy.sparse import diags
from scipy.integrate import solve_ivp
from closed_form import closed_form, closed_witness
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

BASE=Path(__file__).resolve().parent
SCENARIOS={'one_end_heating':(1.,0.),'two_end_heating':(1.,1.)}
SENSORS=np.array([.2,.4,.6,.8]); TIMES=np.linspace(0,.2,101); GRIDS=[50,100,200,400,800]
LOCK='b1cb091cb02284237267319ada5f15fd5f256fd75c4a630f402d9a21309ea8ad'

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def csvout(p,rows):
    with open(p,'w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

def exact(x,t,l,r,n=512):
    x=np.asarray(x); t=np.asarray(t); k=np.arange(1,n+1)*np.pi
    bn=-2*(l-r*(-1.)**np.arange(1,n+1))/k
    u=l+(r-l)*x+(np.exp(-t[:,None]*k[None,:]**2)*bn)@np.sin(k[:,None]*x[None,:])
    u[t==0]=0. # initial interior, step imposed at endpoints for t>0
    return u

def semidiscrete(N,t,l,r):
    h=1/N; x=np.arange(1,N)*h; v=l+(r-l)*x
    lam=-4*N*N*np.sin(np.arange(1,N)*np.pi/(2*N))**2
    c=dst(-v,type=1,norm='ortho'); z=np.exp(t[:,None]*lam)*c
    u=v+idst(z,type=1,norm='ortho',axis=1)
    # Integrated nodal interior control-volume balance; fixed-boundary forcing.
    integ=v*t[:,None]+idst(c*np.expm1(t[:,None]*lam)/lam,type=1,norm='ortho',axis=1)
    residual=h*np.sum(u-u[0],axis=1)-((l+r)*t-integ[:,0]-integ[:,-1])/h
    return u,float(np.max(np.abs(residual)))

def bdf(N,t,l,r,rtol,atol):
    A=diags([N*N*np.ones(N-2),-2*N*N*np.ones(N-1),N*N*np.ones(N-2)],[-1,0,1],format='csc')
    f=np.zeros(N-1);f[0]=N*N*l;f[-1]=N*N*r
    sol=solve_ivp(lambda _,u:A@u+f,(0,float(t[-1])),np.zeros(N-1),method='BDF',jac=A,t_eval=t,rtol=rtol,atol=atol)
    if not sol.success:raise RuntimeError(sol.message)
    return sol.y.T,sol.nfev

def Q(a,b,x,y):return np.stack([(a+b-x-y)**2,(a-b+x-y)**2,(a-b-x+y)**2],axis=-1)/16

def evaluate(t,series,scenario,kind):
    rows=[]; worst_bound=-np.inf; witness_gap=0.; nesting=-np.inf
    for i,j in itertools.combinations(range(4),2):
        k,m=[q for q in range(4) if q not in (i,j)]
        a,b,x,y=series[:,i],series[:,j],series[:,k],series[:,m]
        # Numerical roundoff only; true PDE bound is analytically [0,1].
        if min(series.ravel()) < -1e-12 or max(series.ravel()) > 1+1e-12:raise AssertionError('outside declared box')
        a,b=np.clip(a,0,1),np.clip(b,0,1)
        e,d=np.abs(a+b-1),np.abs(a-b); A,B=1+e,1+d
        U=np.stack([A*A,B*B,B*B],axis=-1)/16
        rf,rc,*_=closed_form(a,b,1.); rm=np.maximum(rf,(1+2*e)*(1+2*d)/(2+2*e)/16)
        # Published R121 three-support construction; build center from Q, not a fitted value.
        w=np.clip(1+2*d-16*rm,0,1); p=np.maximum(w*e*e,A*A-16*rm)
        rad=np.divide(p-w*e*e,1-w,out=np.zeros_like(w),where=w<1)
        h=np.sqrt(np.maximum(rad,0)); u=np.clip((a+b+np.where(a+b<=1,h,-h))/2,0,1)
        zf=U/2; zm=(w/2)[:,None]*(Q(a,b,0,1)+Q(a,b,1,0))+(1-w)[:,None]*Q(a,b,u,u)
        xc,yc=closed_witness(a,b,1.); zc=Q(a,b,xc,yc); mean=(a+b)/2; zmean=Q(a,b,mean,mean)
        truth=Q(a,b,x,y); radii=np.stack([rf,rm,rc],axis=1)
        z=np.stack([zf,zm,zc,zmean],axis=1)
        caps=np.max(np.maximum(z,U[:,None,:]-z),axis=2); losses=np.max(np.abs(z-truth[:,None,:]),axis=2)
        witness_gap=max(witness_gap,float(np.max(np.abs(caps[:,:3]-radii))))
        nesting=max(nesting,float(np.max(np.maximum(rf-rm,rm-rc))))
        worst_bound=max(worst_bound,float(np.max(losses-caps)))
        for hidx,tt in enumerate(t):
            rr={'scenario':scenario,'truth_type':kind,'Fo':float(tt),'observed_pair':f'{i+1}-{j+1}', 'a':a[hidx],'b':b[hidx],'hidden_x':x[hidx],'hidden_y':y[hidx]}
            for lidx,name in enumerate(['free','mixed','single','mean']):
                rr['radius_'+name]=float(caps[hidx,lidx]);rr['loss_'+name]=float(losses[hidx,lidx])
            rows.append(rr)
    return rows,{'max_loss_minus_cap':worst_bound,'max_attainment_gap':witness_gap,'max_nesting_violation':nesting}

def main(out):
    out.mkdir(parents=True,exist_ok=True);assert sha(BASE/'closed_form.py')==LOCK
    checks=[]; conv=[]; sensor_rows=[]; external=[]; allrows=[]; summary=[]; diagnostics={}; curves={}
    def check(name,v,lim):checks.append({'test':name,'value':float(v),'limit':float(lim),'pass':bool(v<=lim)})
    for name,(l,r) in SCENARIOS.items():
        truth=exact(SENSORS,TIMES,l,r);check(name+' Fourier truncation',np.max(np.abs(truth-exact(SENSORS,TIMES,l,r,1024))),1e-12)
        prev=None
        for N in GRIDS:
            u,balance=semidiscrete(N,TIMES,l,r); sensor=u[:,(N*SENSORS).round().astype(int)-1]
            err=float(np.max(np.abs(sensor-truth)));order=None if prev is None else float(np.log2(prev/err));conv.append({'scenario':name,'intervals':N,'max_sensor_error':err,'observed_order':order,'discrete_balance_max':balance})
            check(name+f' N{N} interior balance',balance,1e-10)
            check(name+f' N{N} maximum principle',max(0.,float(-u.min()),float(u.max()-1)),1e-12)
            if prev is not None:check(name+f' N{N} convergence ratio',err/prev,.35)
            prev=err
            if N==100:
                ref=sensor.copy(); independent,nfev=bdf(N,TIMES,l,r,1e-9,1e-11);tight,nfev2=bdf(N,TIMES,l,r,1e-11,1e-13)
                check(name+' BDF vs sine diagonalization',np.max(np.abs(independent-u)),2e-8)
                check(name+' BDF tolerance sensitivity',np.max(np.abs(tight-independent)),2e-8)
                diagnostics[name]={'BDF_nfev':nfev,'tight_BDF_nfev':nfev2}
                for tt,vec in zip(TIMES,ref):external.append(dict(scenario=name,Fo=tt,T1=vec[0],T2=vec[1],T3=vec[2],T4=vec[3]))
        check(name+' fine mesh sensor error',err,1e-5)
        # Reflection for cooling is not an independent simulation family.
        Qheat=Q(*truth.T);Qcool=Q(*(1-truth).T)
        check(name+' temperature reflection invariance',np.max(np.abs(Qheat-Qcool)),1e-12)
        curves[name]=(truth,sensor)
        for tt,aa,bb in zip(TIMES,truth,sensor):sensor_rows.append({'scenario':name,'Fo':tt,**{f'exact_T{i+1}':aa[i] for i in range(4)},**{f'FD800_T{i+1}':bb[i] for i in range(4)}})
        for kind,ss in [('analytic',truth),('FD800',sensor)]:
            rr,dd=evaluate(TIMES,ss,name,kind);allrows.extend(rr)
            for k,v in dd.items():check(name+' '+kind+' '+k,v,2e-12)
            for method in ['free','mixed','single','mean']:
                ls=np.array([v['loss_'+method] for v in rr]);cs=np.array([v['radius_'+method] for v in rr]); summary.append({'scenario':name,'truth_type':kind,'method':method,'pair_time_rows':len(rr),'median_realized_loss':float(np.median(ls)),'max_realized_loss':float(ls.max()),'median_conditional_cap':float(np.median(cs)),'max_conditional_cap':float(cs.max())})
    csvout(out/'mesh_convergence.csv',conv);csvout(out/'sensor_trajectories.csv',sensor_rows);csvout(out/'cross_solver_reference_N100.csv',external);csvout(out/'pair_time_diagnostics.csv',allrows);csvout(out/'summary.csv',summary)
    audit={'status':'PASS' if all(x['pass'] for x in checks) else 'FAIL','checks':checks,'n_checks':len(checks),'n_pass':sum(x['pass'] for x in checks),'pair_time_rows_per_truth':len(allrows)//2,'scope':'Dependent canonical conduction scenario snapshots; no experimental data or physical tank validation. Floating point witness comparisons, not exact arithmetic certificates. No manuscript promotion.','model_sha256':LOCK,'environment':{'python':platform.python_version(),'numpy':np.__version__,'scipy':scipy.__version__,'matplotlib':matplotlib.__version__},'diagnostics':diagnostics}
    (out/'audit.json').write_text(json.dumps(audit,indent=2)+'\n')
    fig,axes=plt.subplots(1,2,figsize=(10,3.8),sharey=True)
    for ax,(name,(a,b)) in zip(axes,curves.items()):
        for i in range(4):ax.plot(TIMES,a[:,i],label=f'T{i+1}: x/L={SENSORS[i]:.1f}');ax.plot(TIMES[::10],b[::10,i],'.',ms=3,color=ax.lines[-1].get_color())
        ax.set_title(name.replace('_',' ').capitalize());ax.set_xlabel('Fourier number');ax.grid(alpha=.2)
    axes[0].set_ylabel('Dimensionless temperature');axes[1].legend(fontsize=8,loc='lower right');fig.tight_layout();fig.savefig(out/'sensor_trajectories.png',dpi=180);plt.close(fig)
    print(json.dumps({'status':audit['status'],'checks':audit['n_checks'],'passed':audit['n_pass'],'rows':len(allrows),'fine_mesh_errors':{x['scenario']:x['max_sensor_error'] for x in conv if x['intervals']==GRIDS[-1]}},indent=2));
    if audit['status']!='PASS':raise SystemExit(1)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--out',type=Path,default=BASE/'results');main(p.parse_args().out)
