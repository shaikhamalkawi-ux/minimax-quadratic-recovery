"""Conditional minimax radius in the R69 candidate model. No iterative solver."""
import numpy as np
from fractions import Fraction
from decimal import Decimal
from numbers import Integral, Rational
from math import lcm, isfinite

def closed_form(a,b,G):
    """Temperatures a,b in [0,G]; broadcastable inputs, result in K^2.
    Work in dimensionless coordinates for numerical stability; G=0 handled.
    Returns free radius, consistent radius, same-sign radius, opposite-sign radius.
    Floating-point implementation, 1e-150 <= G <= 1e150 (or G=0).
    This is not exact evaluation of arbitrary algebraic radii.
    """
    a,b=np.broadcast_arrays(np.asarray(a,dtype=float),np.asarray(b,dtype=float))
    if not np.isfinite(G) or G<0 or not np.isfinite(a).all() or not np.isfinite(b).all() or (a<0).any() or (b<0).any() or (a>G).any() or (b>G).any():
        raise ValueError('Requires finite a,b in [0,G], G>=0')
    if G==0:
        z=np.zeros_like(a);return z,z.copy(),z.copy(),z.copy()
    if not 1e-150 <= G <= 1e150:
        raise ValueError("Floating radius requires 1e-150 <= G <= 1e150; use exact equality classifier for rational inputs")
    a,b=a/G,b/G
    e=np.abs(a+b-1);d=np.abs(a-b)
    A=1+e;B=1+d
    aa=A*A;bb=B*B
    r0=np.maximum(aa,bb)/2
    r1=np.maximum(r0,1+2*d)
    L=A-d
    diff=np.abs(aa-bb)
    # Both square roots active at the inverse threshold iff L^2 >= |aa-bb|.
    # L=0 necessarily implies A=1, B=2; use one-active branch.
    with np.errstate(divide='ignore',invalid='ignore'):
        h=(L*L+aa-bb)/(2*L)
    rc=np.where((L>0)&(L*L>=diff),aa-h*h,np.maximum(aa,bb)-L*L)
    ro=np.maximum.reduce([r0,(d+np.sqrt(bb/2-d*d))**2,4*d,rc])
    scale=G*G/16
    return r0*scale,np.minimum(r1,ro)*scale,r1*scale,ro*scale

def _rational(value):
    """Scalar exact input; floats retain their exact binary value, not a guessed decimal."""
    if isinstance(value,(bool,np.bool_)):
        raise TypeError('Boolean is not a temperature')
    if isinstance(value, (float,np.floating)):
        if not np.isfinite(value):raise ValueError('Nonfinite temperature')
        # as_integer_ratio also preserves the original precision of numpy floats.
        n,d=value.as_integer_ratio();return Fraction(int(n),int(d))
    if isinstance(value,Integral):return Fraction(int(value))
    if isinstance(value,(Rational,Decimal,str)):
        return Fraction(value)
    raise TypeError('Use scalar integers, Fraction, Decimal, decimal/rational strings, or finite floats')

def zero_premium(a,b,G):
    """Exact scalar equality for rational input values, with no tolerance.

    Decimal or string inputs preserve intended decimal values; float inputs are
    interpreted as their exact stored binary rational numbers. G=0 is equality,
    but the relative ratio is undefined there. Invalid boxes raise ValueError.
    """
    a,b,g=map(_rational,(a,b,G))
    if not (g>=0 and 0<=a<=g and 0<=b<=g):raise ValueError('Requires a,b in [0,G], G>=0')
    if g==0:return True
    k=lcm(a.denominator,b.denominator,g.denominator)
    a,b,g=(v.numerator*(k//v.denominator) for v in (a,b,g))
    e,d=abs(a+b-g),abs(a-b)
    if e<=d:return False
    A,B=g+e,g+d
    J=max(0,2*B*B-A*A)
    if 2*d*d>=J:return True
    t=A-d;C=2*t*t+A*A-J
    return t>=0 and 2*t*t>=A*A and C>=0 and C*C>=8*A*A*t*t

def zero_premium_approx(a,b,G,rtol=1e-12):
    """Broadcastable relative-gap diagnostic, NOT a certificate of exact equality.

    The tolerance is dimensionless and is relative to the positive free radius.
    A sufficiently small positive premium can still be classified as near-zero.
    """
    if not isfinite(rtol) or rtol<0:raise ValueError('rtol must be finite and nonnegative')
    f,c,_,_=closed_form(a,b,G)
    if G==0:return np.ones_like(f,dtype=bool)
    return np.abs(c/f-1)<=rtol

def closed_witness(a,b,G):
    """A deterministic minimax witness, NOT the historical near-mean selector.
    Arithmetic in normalized coordinates; clamp only final roundoff to [0,1].
    """
    a,b=np.broadcast_arrays(np.asarray(a,dtype=float),np.asarray(b,dtype=float))
    _,_,same,opp=closed_form(a,b,G)
    if G==0:
        z=np.zeros_like(a);return z,z.copy()
    aa,bb=a/G,b/G;s=aa+bb;e=np.abs(s-1);d=np.abs(aa-bb)
    A=1+e;B=1+d;r=np.minimum(same,opp)*16/G**2
    l1=np.sqrt(np.maximum(A*A-r,0));l2=np.sqrt(np.maximum(B*B-r,0))
    u=1+np.where(s>=1,-1,1)*np.maximum(l1-e,0)
    v=np.where(same<=opp,0,d+l2)
    x=(u+v)/2;y=(u-v)/2
    if np.any(x < -1e-12) or np.any(x>1+1e-12) or np.any(y < -1e-12) or np.any(y>1+1e-12):
        raise ArithmeticError('Unexpected diamond violation')
    return np.clip(x,0,1)*G,np.clip(y,0,1)*G

def equality_region(a,b,G):
    """Approximate analytic-region visualization (floating implementation).
    The slack is dimensionless; this is not an exact decision function.
    Use zero_premium for exact rational classification.
    """
    a,b=np.broadcast_arrays(np.asarray(a,dtype=float),np.asarray(b,dtype=float))
    closed_form(a,b,G) # validate inputs
    if G==0:return np.ones_like(a,dtype=bool)
    a,b=a/G,b/G;e=np.abs(a+b-1);d=np.abs(a-b);A=1+e;B=1+d
    ell=np.sqrt(np.maximum(B*B-A*A/2,0))
    return (e>d)&((d>=ell-1e-13)|(d+ell<=(1-1/np.sqrt(2))*A+1e-13))
