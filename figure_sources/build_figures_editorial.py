#!/usr/bin/env python3
"""R119 graphical revision only. Rebuild six PDF figures from R118's exact formulas and unchanged public archive.
Usage: python build_figures.py --replay PATH_TO_R118_REPLAY_EXTRACT --out PATH_TO_LATEX_SOURCE
"""
import argparse, csv, io, json, math, sys
from pathlib import Path
from fractions import Fraction as F
from zipfile import ZipFile
from datetime import datetime, timezone
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Rectangle
from matplotlib.lines import Line2D
from matplotlib import colors
p=argparse.ArgumentParser(); p.add_argument('--replay',type=Path,required=True); p.add_argument('--out',type=Path,required=True);args=p.parse_args();out=args.out;out.mkdir(parents=True,exist_ok=True)
sys.path.insert(0,str(args.replay/'code'))
from closed_form import closed_form,closed_witness,zero_premium
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.labelsize':9,'axes.titlesize':10,'axes.titleweight':'bold','xtick.labelsize':8,'ytick.labelsize':8,'legend.fontsize':8,'pdf.fonttype':42,'ps.fonttype':42,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.8,'savefig.facecolor':'white','figure.facecolor':'white','mathtext.fontset':'dejavusans','text.color':'#182534','axes.labelcolor':'#182534','axes.edgecolor':'#182534','xtick.color':'#182534','ytick.color':'#182534'})
NAVY='#182f49'; BLUE='#0072b2'; GREEN='#009e73'; ORANGE='#d55e00'; PURPLE='#7b3294'; GRAY='#546474'; PALE='#e9ecef'; GRID='#dbe2e9'; GOLD='#f2d24b'
metadata={'Creator':'Matplotlib','CreationDate':datetime(2026,12,3,3,tzinfo=timezone.utc),'ModDate':datetime(2026,12,3,3,tzinfo=timezone.utc)}
from figure_editorial_hook import apply
fidelity={}
def save(fig,name):
    fidelity[name]=apply(fig,name)
    fig.savefig(out/name,metadata=metadata,bbox_inches='tight',pad_inches=.055,dpi=300);plt.close(fig)
    (out/'FIGURE_FIDELITY.json').write_text(json.dumps(fidelity,indent=2)+'\n')
def grid(ax): ax.grid(True,color=GRID,lw=.55);ax.set_axisbelow(True)
def panel(ax,title):ax.set_title(title,loc='left',pad=8)
audit={}
# Fig 1: same grids and exact equality predicates; more complete attainment overlays.
G=600; ii,jj=np.meshgrid(np.arange(G+1,dtype=np.int64),np.arange(G+1,dtype=np.int64));a=ii/G;b=jj/G;d=np.abs(a-b);e=np.abs(a+b-1);A=1+e;B=1+d
rf,rc,_,_=closed_form(a,b,1.);rm=np.maximum(rf,((1+2*e)*(1+2*d)/(2+2*e))/16)
di=np.abs(ii-jj);ei=np.abs(ii+jj-G);AI=G+ei;BI=G+di;J=np.maximum(0,2*BI**2-AI**2);t=AI-di;C=2*t**2+AI**2-J
zc=(ei>di)&((2*di**2>=J)|((t>=0)&(2*t**2>=AI**2)&(C>=0)&(C**2>=8*AI**2*t**2)))
zm=G*(G+2*ei)*(G+2*di)<=(G+ei)*np.maximum(AI**2,BI**2)
assert np.all(~zc|zm);assert np.max(np.abs(rc[zc]-rf[zc]))<1e-15; assert np.max(np.abs(rm[zm]-rf[zm]))<1e-15
assert np.allclose(rc/rf,np.minimum(closed_form(a,b,1.)[2],closed_form(a,b,1.)[3])/rf)
assert (rm/rf).max()<=32/27+1e-13 and (rc/rf).max()<=1.8+1e-13
assert np.isclose((rm/rf).max(),32/27)
# Validate a sample of the vectorized rational predicate with the unchanged scalar implementation.
for i,j in [(0,0),(0,300),(600,0),(600,600),(300,300)]+[(int(i),int(j)) for i,j in np.random.default_rng(119).integers(0,G+1,(1024,2))]: assert bool(zc[j,i])==zero_premium(int(i),int(j),G)
fig,axs=plt.subplots(1,2,figsize=(6.65,3.56));fig.subplots_adjust(left=.09,right=.96,bottom=.32,top=.91,wspace=.35)
cmap=plt.get_cmap('cividis').copy();cmap.set_bad(PALE)
for ax,vals,mask,lim,lab,title in zip(axs,[100*(rm/rf-1),100*(rc/rf-1)],[zm,zc],[100*(32/27-1),80],[r'$100(R_{\rm mix}/R_f-1)$ (%)',r'$100(R_c/R_f-1)$ (%)'],['(a) Convex-average premium (%)','(b) Single-state premium (%)']):
    im=ax.imshow(np.ma.masked_where(mask,np.maximum(vals,0)),origin='lower',extent=[-.5/G,1+.5/G,-.5/G,1+.5/G],interpolation='nearest',cmap=cmap,vmin=0,vmax=lim,aspect='equal');ax.set(xlim=(0,1),ylim=(0,1),xlabel=r'$a/G$',ylabel=r'$b/G$',xticks=[0,.25,.5,.75,1],yticks=[0,.25,.5,.75,1]);ax.spines[['top','right']].set_visible(True); panel(ax,title)
    cb=fig.colorbar(im,ax=ax,fraction=.047,pad=.045);cb.ax.tick_params(labelsize=8);cb.set_ticks([0,5,10,15,lim] if lim<20 else [0,20,40,60,80]);cb.ax.set_yticklabels(['0','5','10','15','18.52'] if lim<20 else ['0','20','40','60','80'])
# Attainment curves exact analytical coordinates, not snapped to grid.
axs[0].scatter([0,.5,1,.5],[.5,1,.5,0],s=44,facecolors='none',edgecolors='white',linewidths=2.5,clip_on=False,zorder=5);axs[0].scatter([0,.5,1,.5],[.5,1,.5,0],s=36,facecolors='none',edgecolors=PURPLE,linewidths=1.4,clip_on=False,zorder=6)
ds=1/(np.sqrt(10)-1)
for sign in [-1,1]:
    ss=np.linspace(1-ds,1+ds,101);xx=(ss+sign*ds)/2;yy=(ss-sign*ds)/2
    axs[1].plot(xx,yy,color='white',lw=3.2,zorder=4);axs[1].plot(xx,yy,color=PURPLE,lw=1.8,zorder=5)
    ss=np.linspace(1-.125,1+.125,51);xx=(ss+sign*ds)/2;yy=(ss-sign*ds)/2
    axs[1].plot(xx,yy,color=NAVY,lw=2.8,ls=(0,(3,2)),zorder=6)
    axs[1].plot(xx,yy,color='white',lw=1,ls=(0,(3,2)),zorder=7)
axs[1].scatter([0,1],[1,0],marker='s',s=38,facecolor=NAVY,edgecolor='white',linewidth=1,clip_on=False,zorder=9)
handles=[Line2D([0],[0],marker='s',markersize=7,ls='',mfc=PALE,mec=GRAY,label='Exact zero premium (grid)'),Line2D([0],[0],marker='o',markersize=6,ls='',mfc='none',mec=PURPLE,label=r'$R_{\rm mix}/R_f=32/27$'),Line2D([0],[0],color=PURPLE,lw=2,label=r'$R_c/R_f=9/5$'),Line2D([0],[0],color=NAVY,lw=2.4,ls='--',label=r'$R_c/R_{\rm mix}=9/5$ (subset)'),Line2D([0],[0],marker='s',ls='',mfc=NAVY,mec=NAVY,label=r'$R_c-R_f=G^2/16$')]
fig.legend(handles=handles,loc='lower center',bbox_to_anchor=(.5,.015),ncol=2,frameon=False,columnspacing=1.5,handletextpad=.5,fontsize=8)
# Analytic overlays verify at endpoints and midpoint.
for sign in [-1,1]:
    for ee in [-ds,0,ds,-.125,.125]:
        aa=(1+ee+sign*ds)/2;bb=(1+ee-sign*ds)/2;f,c,*_=closed_form(aa,bb,1);m=max(float(f),(1+2*abs(ee))*(1+2*ds)/(2+2*abs(ee))/16)
        assert np.isclose(c/f,1.8,rtol=0,atol=1e-12)
        if abs(ee)<=.125:assert np.isclose(c/m,1.8,rtol=0,atol=1e-12)
for aa,bb in [(0,1),(1,0)]:f,c,*_=closed_form(aa,bb,1);assert np.isclose(c-f,1/16)
audit['figure1']={'grid_points':int(ii.size),'exact_zero_class_subset':True,'scalar_integer_spot_checks':1029,'max_mixed_ratio_grid':float((rm/rf).max()),'max_single_ratio_grid':float((rc/rf).max()),'attainment_overlays':'analytic loci verified at representative endpoints and interior points'}
save(fig,'consistency_geometry.pdf')
# Fig 2: same geometry and witnesses, consistent marker shapes and unobstructed labels.
fig,ax=plt.subplots(1,2,figsize=(6.6,3.0));fig.subplots_adjust(left=.09,right=.975,bottom=.18,top=.87,wspace=.33)
for q in ax:grid(q);q.set_aspect('equal',adjustable='box')
ax[0].add_patch(Polygon([[0,0],[1,1],[2,0],[1,-1]],closed=True,fc='#e8f0f7',ec=NAVY,lw=1.4,zorder=1));ax[0].axvline(1,color=GRAY,lw=.7,ls=':');ax[0].axhline(0,color=GRAY,lw=.7,ls=':');ax[0].set(xlim=(-.14,2.18),ylim=(-1.25,1.25),xticks=[0,1,2],yticks=[-1,0,1],xlabel=r'$u=x+y$',ylabel=r'$v=x-y$');panel(ax[0],'(a) Admissible completions')
P=[(1,1),(0,1),(1,0)];marks=['s','D','^'];cc=[ORANGE,BLUE,GREEN];Z=[]
for idx,((x,y),m,c) in enumerate(zip(P,marks,cc),1):
    u=x+y;v=x-y;z=((.5-u)**2,(-.5+v)**2,(-.5-v)**2);Z.append(z);ax[0].scatter(u,v,marker=m,s=52,c=c,ec='white',lw=.8,zorder=5);positions={1:(1.96,.72),2:(1,-1.13),3:(1,1.13)};ax[0].annotate(rf'$P_{idx}:({x},{y})$',(u,v),xytext=positions[idx],textcoords='data',ha='right' if idx==1 else 'center',va='center',fontsize=8.7,color=NAVY,arrowprops={'arrowstyle':'-','lw':.65,'color':GRAY} if idx==1 else None)
ax[0].scatter(0,0,s=22,fc='white',ec=GRAY,zorder=5);ax[0].annotate('Other corner',(0,0),xytext=(.04,-.57),textcoords='data',fontsize=8,color=GRAY,arrowprops={'arrowstyle':'-','lw':.65,'color':GRAY})
Z=np.array(Z);assert np.allclose(Z.sum(axis=1),11/4);zstar=Z.mean(axis=0);assert np.allclose(zstar,11/12)
ax[1].add_patch(Polygon(Z[:,1:3],closed=True,fc='#e8f0f7',ec=NAVY,lw=1.4,zorder=1));ax[1].set(xlim=(.04,2.51),ylim=(.04,2.51),xticks=[.25,1.25,2.25],yticks=[.25,1.25,2.25],xlabel=r'Scaled output $z_2$',ylabel=r'Scaled output $z_3$');panel(ax[1],'(b) Exposed triangular face')
for idx,(z,m,c) in enumerate(zip(Z,marks,cc),1):
    ax[1].plot([z[1],zstar[1]],[z[2],zstar[2]],ls='--',lw=.8,color=GRAY,zorder=2);ax[1].scatter(z[1],z[2],marker=m,s=52,c=c,ec='white',lw=.8,zorder=5);off={1:(8,9),2:(-7,9),3:(8,-8)}[idx];ax[1].annotate(rf'$16Q(P_{idx})$',(z[1],z[2]),xytext=off,textcoords='offset points',ha='right' if idx==2 else 'left',va='center',fontsize=8.5)
ax[1].scatter(zstar[1],zstar[2],marker='*',s=95,c=PURPLE,ec='white',lw=.6,zorder=6);ax[1].annotate(r'$z_{\rm mix}=(11/12,11/12,11/12)$'+'\n'+r'$w_1=w_2=w_3=1/3$',(zstar[1],zstar[2]),xytext=(.64,1.86),textcoords='data',arrowprops={'arrowstyle':'-','color':PURPLE,'lw':.9},ha='left',va='center',fontsize=8.1,color=PURPLE,bbox={'fc':'white','ec':'none','pad':1.5});ax[1].text(1.53,2.39,r'$z_1+z_2+z_3=11/4$',ha='center',fontsize=8.3)
audit['figure2']={'vertices':Z.tolist(),'centroid':zstar.tolist(),'weights':[1/3]*3,'exact_centroid':'(11/12,11/12,11/12)'};save(fig,'three_state_geometry.pdf')
# New Fig 3: illustration of existing Proposition 3, not additional theorem or experiment.
a0,b0=F(3,20),F(11,20);s=a0+b0;d0=b0-a0;rr=F(187,100);eps=rr/16;A0=1+abs(s-1);B0=1+d0;assert B0**2-rr==F(9,100) and A0**2<rr
h=math.sqrt(float(rr));lo=.7;hi=h-.4;p0=(F(11,20),F(1,20));uv=(p0[0]+p0[1],p0[0]-p0[1]);clip=(uv[0],F(7,10));best=(F(7,10),F(7,10));assert abs(clip[1])>clip[0] and abs(best[1])<=best[0];x=(best[0]+best[1])/2;y=(best[0]-best[1])/2
q=[(s-x-y)**2,(a0-b0+x-y)**2,(a0-b0-x+y)**2];U=[A0**2,B0**2,B0**2];cap=max(max(zi,Ui-zi) for zi,Ui in zip(q,U));assert cap==rr
obj=((best[0]-uv[0])**2+(best[1]-uv[1])**2)/2;assert obj==F(1,40)
central=(uv[0],F(1,10));central_obj=((central[0]-uv[0])**2+(central[1]-uv[1])**2)/2;assert central_obj==F(2,25)>obj
# Positive outer strip nearest at v=.7,u=.7 by monotonic squared distance; negative branch has greater |v-v0|.
fig,axs=plt.subplots(1,2,figsize=(6.6,3.48));fig.subplots_adjust(left=.09,right=.98,top=.90,bottom=.34,wspace=.31)
for ax in axs:
    ax.add_patch(Polygon([[0,0],[1,1],[2,0],[1,-1]],closed=True,fc='#f2f4f6',ec=NAVY,lw=1.25,zorder=1));grid(ax);ax.set(xlabel=r'$u=x+y$',ylabel=r'$v=x-y$');ax.set_aspect('equal',adjustable='box')
    for l,h0 in [(-.1,.1),(lo,hi),(-hi,-lo)]:
        ax.add_patch(Rectangle((0,l),2,h0-l,fc='#fff1cf',ec='#c89335',ls='--',lw=.8,alpha=.65,zorder=2))
    # Intersections with diamond exactly: central hexagon and two trapezoids.
    verts=[[(0,0),(.1,.1),(1.9,.1),(2,0),(1.9,-.1),(.1,-.1)],[(lo,lo),(hi,hi),(2-hi,hi),(2-lo,lo)],[(lo,-lo),(hi,-hi),(2-hi,-hi),(2-lo,-lo)]]
    for vs in verts:ax.add_patch(Polygon(vs,closed=True,fc='#a9dccc',ec=GREEN,lw=1.0,zorder=3))
    ax.plot([float(uv[0]),float(clip[0])],[float(uv[1]),float(clip[1])],color=ORANGE,ls='--',lw=1,zorder=4)
    ax.plot([float(uv[0]),float(best[0])],[float(uv[1]),float(best[1])],color=PURPLE,lw=1.5,zorder=4)
    ax.scatter(*map(float,uv),s=38,c=BLUE,marker='o',ec='white',lw=.6,zorder=6)
    ax.scatter(*map(float,clip),s=55,c=ORANGE,marker='x',lw=1.6,zorder=6)
    ax.scatter(*map(float,best),s=95,c=PURPLE,marker='*',ec='white',lw=.6,zorder=7)
axs[0].set(xlim=(-.06,2.06),ylim=(-1.05,1.05),xticks=[0,1,2],yticks=[-1,0,1]);panel(axs[0],'(a) All feasible intersections');axs[0].text(1,0,'Central strip',ha='center',va='center',fontsize=7.6)
axs[1].set(xlim=(.39,1.03),ylim=(.36,1.0),xticks=[.4,.6,.8,1],yticks=[.4,.6,.8,1]);panel(axs[1],'(b) Why the edge is needed');axs[1].annotate(r'Preferred $(0.6,0.5)$',(.6,.5),xytext=(.42,.41),fontsize=8,ha='left',arrowprops={'arrowstyle':'-','color':BLUE,'lw':.8});axs[1].annotate('Rectangle clip\n(outside diamond)',(.6,.7),xytext=(.41,.88),fontsize=8,color=ORANGE,ha='left',arrowprops={'arrowstyle':'-','color':ORANGE,'lw':.8});axs[1].annotate(r'Nearest $(0.7,0.7)$',(.7,.7),xytext=(.77,.54),fontsize=8,color=PURPLE,ha='left',arrowprops={'arrowstyle':'-','color':PURPLE,'lw':.8})
fig.legend(handles=[Line2D([0],[0],color=NAVY,lw=1.25,label='Nominal box boundary'),Line2D([0],[0],color='#c89335',ls='--',label='Signed-band union (displayed part)'),Line2D([0],[0],marker='s',ls='',mfc='#a9dccc',mec=GREEN,label='Feasible intersection')],loc='lower center',bbox_to_anchor=(.5,.02),ncol=2,frameon=False,columnspacing=1.25,fontsize=7.7)
audit['figure3']={'input':'G=1, a=3/20, b=11/20, eta=0, epsilon=187/1600','scaled_tolerance':str(rr),'preferred_xy':list(map(str,p0)),'rejected_rectangle_clip_uv':list(map(str,clip)),'nearest_uv':list(map(str,best)),'nearest_xy':[str(x),str(y)],'exact_scaled_cap':str(cap),'squared_distance_xy':str(obj),'central_branch_best_squared_distance':str(central_obj),'interpretation':'Illustration of existing Proposition 3. No measured observation, fitted parameter, new theorem or changed result.'};save(fig,'minimum_change_geometry.pdf')
# Fig S1: unchanged curves, distinguish envelope from reference radii.
v=np.linspace(0,1,601);A=B=1.5;d=.5;fs=[np.full_like(v,A*A/2),2*A*v-v*v,(d+v)**2,B*B-(d-v)**2];env=np.max(fs,axis=0);assert env[0]==2 and env.min()==2
fig,ax=plt.subplots(figsize=(6.6,3.05));fig.subplots_adjust(left=.1,right=.98,top=.72,bottom=.18);grid(ax)
for vals,label,col,ls in zip(fs,[r'$A^2/2=r_f$',r'$2Av-v^2$',r'$(d+v)^2$',r'$B^2-(d-v)^2$'],[GRAY,BLUE,GREEN,ORANGE],[':', '--','-.','--']):ax.plot(v,vals,label=label,c=col,ls=ls,lw=1.3,zorder=3)
ax.plot(v,env,label='Maximum envelope',c=NAVY,lw=2.5,zorder=2);ax.axhline(4/3,c=PURPLE,lw=1.15,label=r'$r_{\rm mix}=4/3$',zorder=2);ax.axvline(.5,c=GRAY,ls=':',lw=.8);ax.text(.51,.06,r'$v=d$',fontsize=8,color=GRAY);ax.scatter(0,2,fc='white',ec=NAVY,s=32,lw=1.4,zorder=6,clip_on=False);ax.annotate(r'Minimum: $r_c=2$ at $v=0$',(0,2),xytext=(.07,2.39),ha='left',va='center',arrowprops={'arrowstyle':'-','color':NAVY,'lw':.9},fontsize=9);ax.set(xlim=(0,1),ylim=(0,2.57),xlabel=r'Missing-coordinate contrast magnitude $v=|x-y|$',ylabel='Scaled radius');handles,labels=ax.get_legend_handles_labels();order=[4,0,1,2,3,5];fig.legend([handles[i] for i in order],[labels[i] for i in order],ncol=3,frameon=False,loc='upper center',bbox_to_anchor=(.53,.99),columnspacing=1.15,handlelength=2.4,fontsize=8.4)
audit['figureS1']={'minimum':float(env.min()),'minimizer':float(v[env.argmin()]),'r_free':'9/8','r_mix':'4/3'};save(fig,'scalar_envelope.pdf')
# Fig S2: plot from archived unrounded ledger, not values typed from graphic.
rows=list(csv.DictReader((args.replay/'results/mixed_realized/mixed_realized_pooled.csv').open()));assert len(rows)==5
names=[f'{r["family"].capitalize() if r["family"]!="GeoTES" else "GeoTES"}  {r["G_C"]}' for r in rows];fig,axs=plt.subplots(1,2,figsize=(6.6,3.05),sharey=True);fig.subplots_adjust(left=.20,right=.99,bottom=.15,top=.75,wspace=.19)
labels=['Mean completion','Free','Convex average','Single state'];keys=['mean','free','mixed','consistent'];cs=[GRAY,BLUE,GREEN,ORANGE];ms=['o','s','D','^'];yy=np.arange(5)[::-1]
for ax,metric,title,xlab,xlim in [(axs[0],'median_actual','(a) Retrospective error','Median realized loss (K²)',(40,1e5)),(axs[1],'max_guarantee','(b) Worst-case guarantee','Maximum conditional cap (K²)',(7e3,1.6e5))]:
    for row in np.arange(5):ax.axhspan(row-.49,row+.49,fc='#f5f7f9' if row%2==0 else 'white',zorder=0)
    for i,k in enumerate(keys):ax.scatter([float(r[f'{metric}_{k}']) for r in rows],yy+(.18-.12*i),marker=ms[i],c=cs[i],s=25,linewidths=.25,edgecolors='white',zorder=5,label=labels[i]);
    ax.set_xscale('log');ax.set(xlim=xlim,ylim=(-.5,4.5),xlabel=xlab,yticks=yy);ax.grid(axis='x',color=GRID,lw=.6,which='major');ax.set_axisbelow(True);panel(ax,title);ax.tick_params(axis='y',length=0)
axs[0].set_yticklabels(names);axs[1].tick_params(labelleft=False)
fig.legend([Line2D([0],[0],marker=m,ls='',mfc=c,mec=c,ms=5,label=l) for m,c,l in zip(ms,cs,labels)],labels,loc='upper center',bbox_to_anchor=(.56,.99),ncol=4,frameon=False,columnspacing=1.1,handletextpad=.3,fontsize=8.1)
audit['figureS2']={'source':'results/mixed_realized/mixed_realized_pooled.csv','panels':len(rows),'values':40,'unrounded_source_values_used':True};save(fig,'error_guarantee_comparison.pdf')
# Fig S3: original measured row, no fictitious apparatus or spatial interpolation.
zz=ZipFile(next((args.replay/'source').glob('Temperature and velocity*.zip')));nm=next(x for x in zz.namelist() if x.endswith('Case_A.csv'));row=list(csv.DictReader(io.StringIO(zz.read(nm).decode('utf-8-sig'))))[110];temps=[F(row[f'$T_{i}$']) for i in range(1,8)];assert row['Time']=='2024-03-31 12:36:00' and F(row['Time exp.'])==3300
av,bv=temps[0],temps[6];xt,yt=temps[2],temps[4];Gv=F(560)
def Q(aa,bb,xx,yy):return [(aa+bb-xx-yy)**2/16,(aa-bb+xx-yy)**2/16,(aa-bb-xx+yy)**2/16]
truth=Q(av,bv,xt,yt);U=[(Gv+abs(av+bv-Gv))**2/16,(Gv+abs(av-bv))**2/16,(Gv+abs(av-bv))**2/16];f=max(U)/2;mean=Q(av,bv,(av+bv)/2,(av+bv)/2);mid=[u/2 for u in U];loss=lambda z:max(abs(i-j) for i,j in zip(z,truth));guar=lambda z:max(max(abs(zi),abs(ui-zi)) for zi,ui in zip(z,U));rfv,rcv,*_=closed_form(float(av),float(bv),560.);assert zero_premium(av,bv,Gv);assert np.isclose(float(f),rcv) and np.isclose(float(f),rfv)
# Verify the three fixed minimax witnesses: consistent chosen by closed-form and convex average by S9.
aN=float(av/Gv);bN=float(bv/Gv);dN=abs(aN-bN);eN=abs(aN+bN-1);An=1+eN;Bn=1+dN;rfn=max(An**2,Bn**2)/2;rmn=max(rfn,(1+2*eN)*(1+2*dN)/(2+2*eN));m=max(0,1+2*dN-rmn);qN=dN**2+m;pN=max(m*eN**2,An**2-rmn);mix=np.array([pN,qN,qN])*560**2/16;wx,wy=closed_witness(float(av),float(bv),560.);single=Q(float(av),float(bv),float(wx),float(wy));assert max(abs(float(loss(mix))-float(loss(mid))),abs(float(loss(single))-float(loss(mid))),abs(float(guar(mix))-float(f)),abs(float(guar(single))-float(f)))<1e-8; assert (round(float(loss(mean)),2),round(float(guar(mean)),2),round(float(loss(mid)),2),round(float(f),2))==(220.57,54571.30,27272.87,27285.65)
fig=plt.figure(figsize=(6.6,4.0));gs=fig.add_gridspec(2,1,height_ratios=[1.4,1],hspace=.48,left=.10,right=.98,bottom=.045,top=.85);ax=fig.add_subplot(gs[0]);grid(ax);panel(ax,'(a) Recorded channels; only T1 and T7 are observed')
for i,T in enumerate(temps,1):
    marker,c,sz=('o',BLUE,49) if i in (1,7) else ('D',ORANGE,49) if i in (3,5) else ('o',GRAY,26)
    ax.scatter(i,float(T),marker=marker,c=c,s=sz,ec='white',lw=.55,zorder=4);ax.annotate(f'{float(T):.2f}',(i,float(T)),xytext=(0,7),textcoords='offset points',ha='center',fontsize=8,color=c)
ax.set(xlim=(.55,7.45),ylim=(35,153),xticks=np.arange(1,8),xticklabels=[f'T{i}' for i in range(1,8)],ylabel='Recorded temperature (°C)');ax.grid(axis='x',visible=False)
fig.legend(handles=[Line2D([0],[0],marker='o',ls='',mfc=BLUE,mec=BLUE,label='Observed'),Line2D([0],[0],marker='D',ls='',mfc=ORANGE,mec=ORANGE,label='Held out'),Line2D([0],[0],marker='o',ls='',mfc=GRAY,mec=GRAY,label='Other measured channels')],loc='upper center',bbox_to_anchor=(.55,.98),ncol=3,frameon=False,fontsize=8.3)
ax2=fig.add_subplot(gs[1]);ax2.axis('off');ax2.set_title('(b) Recovery comparison, illustrative [0, 560] °C box',loc='left',fontsize=10,pad=5,fontweight='bold')
data=[['Mean completion',f'{float(loss(mean)):,.2f}',f'{float(guar(mean)):,.2f}'],['Free, convex-average,\nsingle-state minimax',f'{float(loss(mid)):,.2f}',f'{float(f):,.2f}']]
tab=ax2.table(cellText=data,colLabels=['Fixed selectors','Realized loss (K²)','Conditional cap (K²)'],colWidths=[.44,.28,.28],cellLoc='right',colLoc='right',bbox=[0,.18,1,.78]);tab.auto_set_font_size(False);tab.set_fontsize(8.4)
for (r,c),cell in tab.get_celld().items():cell.set_edgecolor(GRID);cell.set_linewidth(.5);cell.set_facecolor('#e9eef4' if r==0 else '#f7f9fb' if r==2 else 'white');cell.set_text_props(ha='left' if c==0 else 'right',weight='bold' if r==0 else 'normal');cell.PAD=.06
ax2.text(0,.035,'Both consistency premiums are exactly zero for this pair.',fontsize=8.3,color=NAVY,weight='bold',transform=ax2.transAxes)
audit['figureS3']={'source':'Case_A.csv','native_row_zero_based':110,'timestamp':row['Time'],'elapsed_s':row['Time exp.'],'temperatures_C':list(map(str,temps)),'selected_quartet':['T1','T7','T3','T5'],'mean_loss':float(loss(mean)),'mean_cap':float(guar(mean)),'free_loss':float(loss(mid)),'mixed_loss':float(loss(mix)),'single_loss':float(loss(single)),'minimax_cap':float(f),'exact_zero_premium':True,'merger':'Three identical displayed rows merged; all four selectors retained.'};save(fig,'packed_bed_application.pdf')
(out/'FIGURE_NUMERIC_AUDIT.json').write_text(json.dumps(audit,indent=2)+'\n');print(json.dumps(audit,indent=2))
