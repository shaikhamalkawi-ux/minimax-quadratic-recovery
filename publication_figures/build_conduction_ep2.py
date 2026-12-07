"""Rebuild publication figures and reproduce the N800 recovery table from archived native CSV.
No new simulation engine execution; no calibration; no private machine paths.
"""
from pathlib import Path
import argparse, csv, hashlib, json, sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import LogFormatterMathtext
p=argparse.ArgumentParser(description=__doc__)
p.add_argument('--repo',type=Path,default=Path(__file__).resolve().parent.parent,
               help='Repository root containing conduction/inputs')
p.add_argument('--out',type=Path,required=True,help='Directory for figures and replay audit')
args=p.parse_args()
root=args.repo.resolve() / 'conduction'
for row in json.loads((root/'INPUT_MANIFEST.json').read_text()):
    assert hashlib.sha256((root/row['path']).read_bytes()).hexdigest()==row['sha256'],row['path']
I=root/'inputs'; out=args.out.resolve();out.mkdir(parents=True,exist_ok=True)
t=np.arange(101)*.002
scenarios=('one_end_heating','two_end_heating')
labels=('One-end heating','Two-end heating')
# Native duplicate terminal sample must agree within the same registered numeric tolerance.
def read_native(N,sn,configuration=None):
    path=(I/f'native_N{N}'/f'{sn}_res.csv') if configuration is None else (I/'native_temporal'/configuration/f'{sn}_res.csv')
    with path.open() as f:
        rows=list(csv.DictReader(f))
    cols=['time','T1','T2','T3','T4']; a=np.array([[float(r[c]) for c in cols] for r in rows]); assert np.isfinite(a).all()
    selected=[]
    for ti in t:
        z=a[np.abs(a[:,0]-ti)<=1e-10];assert len(z)>0 and np.max(abs(z[:,1:]-z[-1,1:]))<=1e-7
        selected.append(z[-1,1:])
    return np.array(selected)
def rows(f):
    with f.open() as x:return list(csv.DictReader(x))
analytic=rows(I/'python/python_sensor_trajectories.csv'); mesh=rows(I/'audit/native_mesh_recomputed.csv'); temporal=rows(I/'audit/native_temporal_recomputed.csv'); summary=rows(I/'audit/native_N800_recovery_summary.csv')
# Reuse the unchanged recovery algorithm and the same deterministic selection.
sys.path.insert(0,str(I/'python'))
from run_benchmark import evaluate, exact, semidiscrete
# Recalculate the plotted maxima from all native mesh and corrected time-tolerance records.
checks=[]
for sn,r in zip(scenarios,(0.,1.)):
    truth=exact(np.arange(1,5)/5,t,1.,r)
    for N in (50,100,200,400,800):
        u=read_native(N,sn); val=float(np.max(abs(u-truth)))
        old=float(next(x for x in mesh if x['scenario']==sn and int(x['N'])==N)['sensor_vs_analytic'])
        assert abs(val-old)<=2e-12,(sn,N,val,old)
        checks.append({'scenario':sn,'quantity':'continuum sensor error','case':str(N),'value':val,'archived':old})
    ref=rows(I/'python/python_cross_solver_reference_N100.csv'); d=np.array([[float(x[f'T{j}']) for j in range(1,5)] for x in ref if x['scenario']==sn]); assert len(d)==101
    for conf in ('tol_1e6','tol_1e8','tol_1e10','tol_1e12','maxstep_2e3','maxstep_1e3','maxstep_5e4'):
        val=float(np.max(abs(read_native(100,sn,conf)-d))); old=float(next(x for x in temporal if x['scenario']==sn and x['configuration']==conf)['error_vs_frozen'])
        assert abs(val-old)<=2e-12,(sn,conf,val,old);assert (val<=1e-7)==(conf!='tol_1e6')
        checks.append({'scenario':sn,'quantity':'semidiscrete sensor error','case':conf,'value':val,'archived':old})
(out/'figure_input_replay.json').write_text(json.dumps({'status':'PASS','checks':checks,'count':len(checks),'scope':'Recomputed plotted maxima and corrected sensitivity from archived native outputs; not fresh native solver execution.'},indent=2)+'\n')
for sn in scenarios:
    u=read_native(800,sn); rr,dd=evaluate(t,u,sn,'OpenModelica_N800'); assert len(rr)==606 and all(v<=2e-12 for v in dd.values())
    for m in ('free','mixed','single','mean'):
        s=next(r for r in summary if r['scenario']==sn and r['method']==m)
        for field,k,fun in [('median_loss','loss_',np.median),('max_loss','loss_',np.max),('median_cap','radius_',np.median),('max_cap','radius_',np.max)]:
            assert abs(float(s[field])-fun([r[k+m] for r in rr]))<=2e-12,(sn,m,field)
# Use original analytical curves, actual native N100 samples, and audited convergence values.
# The two symmetric sensor pairs overlap by construction; draw both, with distinguishable marker styles.
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.labelsize':10,'axes.titlesize':9.5,'axes.titleweight':'bold','axes.linewidth':.9,'axes.edgecolor':'#333333','xtick.labelsize':9,'ytick.labelsize':9,'text.color':'#222222','axes.labelcolor':'#222222','xtick.color':'#222222','ytick.color':'#222222','pdf.fonttype':42,'ps.fonttype':42,'legend.fontsize':8.5,'savefig.dpi':220})
colors=['#1b587c','#bd5526','#287450','#713d83'];markers=['o','s','^','D'];styles=['-','--','-.',':']
fig,axs=plt.subplots(1,2,figsize=(6.7,2.9),sharey=True,layout='constrained')
for i,(ax,sn,label) in enumerate(zip(axs,scenarios,labels)):
    ar=[r for r in analytic if r['scenario']==sn]; assert len(ar)==101 and np.allclose([float(r['Fo']) for r in ar],t,rtol=0,atol=1e-14)
    yy=np.array([[float(r[f'exact_T{k}']) for k in range(1,5)] for r in ar]);nn=read_native(100,sn)
    for j in range(4):
        ax.plot(t,yy[:,j],color=colors[j],linestyle=styles[j],lw=1.6,label=f'T{j+1}')
        ax.plot(t[j::10],nn[j::10,j],linestyle='none',marker=markers[j],ms=3.2,mew=.7,mfc='white',mec=colors[j])
    ax.set(xlim=(-.003,.203),ylim=(-.025,1.025),xlabel='Fourier number, Fo',title=f'({chr(97+i)}) {label}')
    ax.set_xticks([0,.05,.10,.15,.20]);ax.grid(alpha=.16)
    if i==0: ax.set_ylabel('Normalized temperature');ax.legend(loc='upper left',ncol=2,frameon=False)
    else: ax.text(.022,.965,'T1 overlaps T4; T2 overlaps T3',transform=ax.transAxes,fontsize=7.8,va='top')
fig.savefig(out/'conduction_sensor_trajectories.pdf',metadata={'CreationDate':None,'ModDate':None});fig.savefig(out/'conduction_sensor_trajectories.png');plt.close(fig)
fig,axs=plt.subplots(1,2,figsize=(6.7,3.15),layout='constrained')
for i,(sn,label) in enumerate(zip(scenarios,labels)):
    m=sorted([r for r in mesh if r['scenario']==sn],key=lambda r:int(r['N'])); n=[int(r['N']) for r in m]; e=[float(r['sensor_vs_analytic']) for r in m]
    s=sorted([r for r in temporal if r['scenario']==sn and r['configuration'].startswith('tol_')],key=lambda r:int(r['configuration'].split('e')[1]),reverse=True); tol=[10.**(-int(r['configuration'].split('e')[1])) for r in s];err=[float(r['error_vs_frozen']) for r in s]
    for ax,x,y in [(axs[0],n,e),(axs[1],tol,err)]:
        ax.loglog(x,y,color=colors[i],lw=1.6,linestyle=styles[i],marker=markers[i],ms=5 if i==0 else 3.2,mfc='white' if i==0 else colors[i],label=label)
axs[0].axhline(1e-5,color='#555555',ls=':',lw=1.3,label='Acceptance limit');axs[1].axhline(1e-7,color='#555555',ls=':',lw=1.3)
axs[0].set(title='(a) Spatial convergence',xlabel='Spatial intervals, N',ylabel='Max. sensor error vs continuum');axs[0].set_xticks([50,100,200,400,800],labels=['50','100','200','400','800']);axs[0].minorticks_off()
axs[1].set(title='(b) Tolerance sensitivity, N = 100',xlabel='DASSL tolerance',ylabel='Max. sensor error vs discrete reference');axs[1].set_xticks([1e-12,1e-10,1e-8,1e-6]);axs[1].xaxis.set_major_formatter(LogFormatterMathtext());axs[1].minorticks_off()
for ax in axs: ax.grid(alpha=.16,which='major')
axs[0].legend(loc='upper right',frameon=True,facecolor='white',framealpha=.94,fontsize=7.5)
fig.savefig(out/'conduction_solver_convergence.pdf',metadata={'CreationDate':None,'ModDate':None});fig.savefig(out/'conduction_solver_convergence.png');plt.close(fig)
print('PASS: exact input identity; N800 table independently replayed (32 statistics); plots derived from archived native N100 and audit CSVs.')
