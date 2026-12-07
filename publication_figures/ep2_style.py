from figure_editorial_hook import apply as original, fingerprint
from matplotlib.text import Annotation

def apply(fig,name):
    result=original(fig,name); before=fingerprint(fig)
    for ax in fig.axes:
        ax.tick_params(labelsize=9)
        ax.xaxis.label.set_fontsize(10); ax.yaxis.label.set_fontsize(10)
    for legend in fig.legends:
        for t in legend.get_texts(): t.set_fontsize(9)
    if name=='consistency_geometry.pdf':
        fig.subplots_adjust(bottom=.36,wspace=.40)
    if name=='minimum_change_geometry.pdf':
        for ax in fig.axes:
            for c in ax.collections:
                if hasattr(c,'get_sizes') and len(c.get_sizes()): c.set_sizes(c.get_sizes()*1.2)
    if name=='scalar_envelope.pdf':
        for l in fig.axes[0].lines:
            if l.get_label()=='Maximum envelope':l.set_linewidth(3.8)
    fig.canvas.draw(); assert before==fingerprint(fig),name
    return result
