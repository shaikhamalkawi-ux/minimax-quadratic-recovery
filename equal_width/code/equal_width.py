"""Rational exact radius for common positive interval half-width, from the candidate proof."""
from fractions import Fraction as F
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent/'interval_observations'))
from interval_recovery import H,validated_box

def exact_equal_width_radii(intervals):
    box=validated_box(intervals)
    w=[(b-a)/2 for a,b in box]
    if w[0]<=0 or any(v!=w[0] for v in w):raise ValueError('Requires four equal positive half-widths.')
    c=[(a+b)/2 for a,b in box];s=4*w[0]
    M,N,_=sorted((abs(sum(hj*cj for hj,cj in zip(h,c)))/s for h in H),reverse=True)
    rf=((1+M)**2-max(M-1,F(0))**2)/2
    q=(2*N+1)/(2*(1+M+N))
    pair=(1+N)**2-(N+q)**2
    return rf*s*s/16,max(rf,pair)*s*s/16
