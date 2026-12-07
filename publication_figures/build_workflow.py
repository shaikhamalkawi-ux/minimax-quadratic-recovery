"""Publication schematic of R122 Propositions 3–4; no new results."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Polygon, FancyArrowPatch
from pathlib import Path
import sys
plt.rcParams.update({'font.family':'DejaVu Sans','pdf.fonttype':42,'mathtext.fontset':'dejavusans','font.size':9})
fig,ax=plt.subplots(figsize=(6.7,5.3));fig.subplots_adjust(left=.015,right=.985,bottom=.015,top=.985);ax.set(xlim=(0,105),ylim=(-2,85));ax.axis('off')
ink='#24384c'; line='#34495e'; blue='#e7eef5'; tan='#f4efe3'; green='#e7f1e9'
def box(x,y,w,h,t,fc=blue):
    ax.add_patch(FancyBboxPatch((x-w/2,y-h/2),w,h,boxstyle='round,pad=0.24,rounding_size=.8',fc=fc,ec=ink,lw=1.1));ax.text(x,y,t,ha='center',va='center',fontsize=9,color=ink,linespacing=1.3)
def decision(x,y,w,h,t):
    ax.add_patch(Polygon([(x,y+h/2),(x+w/2,y),(x,y-h/2),(x-w/2,y)],closed=True,fc=tan,ec=ink,lw=1.1));ax.text(x,y,t,ha='center',va='center',fontsize=9,color=ink,linespacing=1.2)
def arrow(a,b,txt=None,at=None):
    ax.add_patch(FancyArrowPatch(a,b,arrowstyle='-|>',mutation_scale=11,linewidth=1.15,color=line,shrinkA=0,shrinkB=0));
    if txt:ax.text(*at,txt,ha='center',va='center',fontsize=8.5,color=ink,bbox={'fc':'white','ec':'none','pad':.5})
def segment(a,b):ax.plot([a[0],b[0]],[a[1],b[1]],lw=1.15,color=line)
box(40,79,72,9,'Inputs: available readings, $B$, $B_\\eta$, $p$, $\\varepsilon$\nFixed query order, scheduled anchors and common guards')
decision(40,64,45,12,'All four exact\nreadings acquired?');arrow((40,74.3),(40,70))
box(84,64,29,10,'Compute recorded\ntarget directly',green);arrow((62.5,64),(69.2,64),'Yes',(66,67))
decision(40,48,47,12,'Allowed prefix and\nguards satisfied?');arrow((40,58),(40,54),'No',(44,56))
box(84,28,29,11,'Acquire next reading\nin fixed order')
segment((63.5,48),(84,48));arrow((84,48),(84,33.7),'No',(69,51))
decision(40,32,50,13,'Preferred $p$ in $B$ and\ncap within tolerance?');arrow((40,42),(40,38.5),'Yes',(44,40.5))
box(10,13,18,9,'Retain $p$',green);segment((15,32),(10,32));arrow((10,32),(10,17.7),'Yes',(6,25))
decision(40,16,36,10,'Feasible repair?');arrow((40,25.5),(40,21),'No',(44,23.2))
box(40,3,34,8,'Repair and accept\nMinimum change',green);arrow((40,11),(40,7.2),'Yes',(44,9.3))
segment((58,16),(84,16));arrow((84,16),(84,22.3),'No',(66,19))
segment((98.7,28),(103,28));segment((103,28),(103,72));segment((103,72),(48,72));arrow((48,72),(40,72))
ax.text(102,50,'Next prefix',rotation=90,va='center',ha='right',fontsize=8,color=ink,bbox={'fc':'white','ec':'none','pad':.3})
fig.savefig(Path(sys.argv[1]),metadata={'CreationDate':None,'ModDate':None},bbox_inches='tight',pad_inches=.035)
