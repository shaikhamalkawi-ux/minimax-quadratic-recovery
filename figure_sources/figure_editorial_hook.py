"""Presentation-only hook; scientific plot construction is unchanged."""
import hashlib,json,numpy as np
from matplotlib.text import Annotation
from matplotlib.collections import PathCollection
from matplotlib.patches import Polygon,Rectangle
from pathlib import Path

def ah(a):
 a=np.ma.asarray(a); return [list(a.shape),str(a.dtype),hashlib.sha256(np.ascontiguousarray(a.data).tobytes()+np.ascontiguousarray(np.ma.getmaskarray(a)).tobytes()).hexdigest()]
def fingerprint(fig):
    # Actual plotted values and geometry, ticks, scales, labels, table entries and scientific legends.
    out=[]
    for ax in fig.axes:
      out.append({'limits':[list(ax.get_xlim()),list(ax.get_ylim())], 'scale':[ax.get_xscale(),ax.get_yscale()], 'ticks':[list(ax.get_xticks()),list(ax.get_yticks())], 'axis_labels':[ax.get_xlabel(),ax.get_ylabel()], 'tick_labels':[[t.get_text() for t in ax.get_xticklabels()],[t.get_text() for t in ax.get_yticklabels()]], 'titles':[ax.get_title(loc=k) for k in ['left','center','right']], 'lines':[[ah(l.get_xdata()),ah(l.get_ydata()),l.get_label(),l.get_linestyle(),str(l.get_marker())] for l in ax.lines], 'collections':[[ah(c.get_offsets()), [ah(p.vertices) for p in c.get_paths()]] for c in ax.collections if isinstance(c,PathCollection)], 'images':[[ah(i.get_array()),list(i.get_extent()),list(i.get_clim()),i.get_cmap().name] for i in ax.images], 'patches':[[type(p).__name__,ah(p.get_path().vertices),str(p.get_facecolor())] for p in ax.patches], 'text':[t.get_text() for t in ax.texts], 'tables':[{str(k):c.get_text().get_text() for k,c in t.get_celld().items()} for t in ax.tables]})
    return {'axes':out,'legends':[[t.get_text() for t in l.get_texts()] for l in fig.legends]}

def apply(fig,name):
    fig.canvas.draw()
    before=fingerprint(fig)
    for ax in fig.axes:
      for s in ax.spines.values(): s.set_color('#101820');s.set_linewidth(1.1)
      ax.tick_params(axis='both',which='both',colors='#101820',width=1.0)
      for t in ax.get_xticklabels()+ax.get_yticklabels():t.set_color('#101820');t.set_fontweight('semibold')
      for t in (ax.xaxis.label,ax.yaxis.label):t.set_color('#101820');t.set_fontweight('medium')
      for l in ax.lines:
        if l.get_color() not in ('white','#ffffff'):l.set_linewidth(max(l.get_linewidth(),1.0))
    if name=='three_state_geometry.pdf':
      a,b=fig.axes[:2]
      for t in a.texts:
        if isinstance(t,Annotation) and t.get_text()=='Other corner':t.set_position((-.09,-.90));t.set_ha('left');t.set_fontsize(7.8)
      for t in b.texts:
        if not isinstance(t,Annotation):continue
        label=t.get_text()
        if 'z_{\\rm mix}' in label:
          t.set_position((1.64,1.73));t.set_ha('center');t.set_fontsize(7.9);t.set_bbox({'fc':'none','ec':'none','pad':0})
        elif '16Q(P_1)' in label:t.set_position((7,-9));t.set_ha('left');t.set_fontsize(8.1)
        elif '16Q(P_2)' in label:t.set_position((-6,-9));t.set_ha('right');t.set_fontsize(8.1)
        elif '16Q(P_3)' in label:t.set_position((9,2));t.set_ha('left');t.set_fontsize(8.1)
    if name=='minimum_change_geometry.pdf':
      for t in fig.axes[1].texts:
        if isinstance(t,Annotation) and 'Preferred' in t.get_text():t.set_position((.76,.40));t.set_ha('center')
    if name=='scalar_envelope.pdf':
      # Preserve coincident active branches, including the dashed components.
      for l in fig.axes[0].lines:
        if l.get_label()=='Maximum envelope':l.set_linewidth(2.8)
    fig.canvas.draw();after=fingerprint(fig)
    if before!=after: raise RuntimeError('Scientific artist fingerprint changed: '+name)
    return {'data_and_labels_before_after_sha256':hashlib.sha256(json.dumps(before,sort_keys=True,default=lambda o:o.item() if isinstance(o,np.generic) else str(o)).encode()).hexdigest(),'identical':True,'axis_count':len(fig.axes),'text_repositioned':name in ['three_state_geometry.pdf','minimum_change_geometry.pdf']}
