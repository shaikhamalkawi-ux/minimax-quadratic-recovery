#!/usr/bin/env python3
"""Exact feasibility checks for rational squared-contrast caps, R69F.
Independent of the closed-form radius and branch-based equality predicate.
Only integers are used in feasibility tests; eight signed boxes are enumerated.
"""
import argparse,csv,itertools,io,json,zipfile
from decimal import Decimal
from pathlib import Path
from xml.etree import ElementTree as ET
import openpyxl
SIGNS=tuple(itertools.product((-1,1),repeat=3))
def sign(v):return (v>0)-(v<0)
def sign1(c,k,n):
    """Sign of c + k sqrt(n), with integer c,k and nonnegative integer n."""
    if k==0 or n==0:return sign(c)
    if c==0:return sign(k)
    if sign(c)==sign(k):return sign(c)
    return sign(c)*sign(c*c-k*k*n)
def sign2(c,k,n,l,m):
    """Sign of c + k sqrt(n) + l sqrt(m), exactly."""
    a=sign1(c,k,n);b=sign(l) if m else 0
    if not a:return b
    if not b or a==b:return a
    return a*sign1(c*c+k*k*n-l*l*m,2*c*k,n)
# An endpoint (c,k,n) represents c + k sqrt(n).
def shift(x,c):return (x[0]+c,x[1],x[2])
def neg(x):return (-x[0],-x[1],x[2])
def cmp(x,y):return sign2(x[0]-y[0],x[1],x[2],-y[1],y[2])
def larger(x,y):return x if cmp(x,y)>=0 else y
def smaller(x,y):return x if cmp(x,y)<=0 else y
def bounds(lo,hi,p):return ((0,1,lo),(0,1,hi)) if p==1 else ((0,-1,hi),(0,-1,lo))
def distance(c,lo,hi):
    z=(c,0,0)
    if cmp(z,lo)<0:return shift(lo,-c)
    if cmp(z,hi)>0:return shift(neg(hi),c)
    return (0,0,0)
def feasible(a,b,g,lower,upper):
    """Existence of x,y in [0,g] satisfying three squared intervals.
    The unsquared coordinates form 8 possible signed rectangles in (u,v).
    Each rectangle intersects the diamond iff its L1 distance to (g,0) <= g.
    """
    if any(l>h or l<0 for l,h in zip(lower,upper)):return False
    s=a+b;d=a-b
    for p,q,t in SIGNS:
        l1,h1=bounds(lower[0],upper[0],p)
        l2,h2=bounds(lower[1],upper[1],q)
        l3,h3=bounds(lower[2],upper[2],t)
        u0,u1=shift(neg(h1),s),shift(neg(l1),s)
        v0=larger(shift(l2,-d),shift(neg(h3),d))
        v1=smaller(shift(h2,-d),shift(neg(l3),d))
        if cmp(u0,u1)>0 or cmp(v0,v1)>0:continue
        du,dv=distance(g,u0,u1),distance(0,v0,v1)
        if sign2(du[0]+dv[0]-g,du[1],du[2],dv[1],dv[2])<=0:return True
    return False

def check(a,b,g):
    # Multiply by 10 so all tested squared caps are integers, including 9 M^2/10.
    a,b,g=10*a,10*b,10*g
    A=g+abs(a+b-g);B=g+abs(a-b);U=(A*A,B*B,B*B);M=max(U);r=M//2
    assert 2*r==M and M%10==0
    def at(cap):return feasible(a,b,g,tuple(max(0,v-cap) for v in U),(cap,)*3)
    equality=at(r)
    assert at(9*M//10),('relative cap',a,b,g)
    assert at(r+g*g),('additive cap',a,b,g)
    mid=tuple(v//2 for v in U);assert all(2*x==y for x,y in zip(mid,U))
    assert not feasible(a,b,g,mid,mid),('midpoint',a,b,g)
    return equality

def predicate(a,b,g):
    # Published exact classifier, used only as a comparator.
    e=abs(a+b-g);d=abs(a-b)
    if e<=d:return False
    A=g+e;B=g+d;J=max(0,2*B*B-A*A)
    if 2*d*d>=J:return True
    t=A-d;C=2*t*t+A*A-J
    return t>=0 and 2*t*t>=A*A and C>=0 and C*C>=8*A*A*t*t

def read_records(root):
    """Read raw decimals independently: CSV strings and original XLSX XML cells."""
    S=root/'source';W=next(S.glob('*.xlsx'));ns={'m':'http://schemas.openxmlformats.org/spreadsheetml/2006/main'}
    w=openpyxl.load_workbook(W,read_only=True,data_only=True);sheets=[];raw_cells=0
    with zipfile.ZipFile(W) as z:
        for i,ws in enumerate(w,1):
            xml=ET.fromstring(z.read(f'xl/worksheets/sheet{i}.xml'))
            vals={c.attrib['r']:c.find('m:v',ns).text for c in xml.findall('.//m:c',ns) if c.find('m:v',ns) is not None and c.attrib['r'].startswith('B') and c.attrib['r']!='B1'}
            d={}
            for j,(ts,num) in enumerate(ws.values,1):
                if j==1:continue
                v=Decimal(vals[f'B{j}']);assert v==Decimal(str(num));assert ts not in d;d[ts]=v;raw_cells+=1
            sheets.append(d)
    assert [len(x) for x in sheets]==[446,446,445,445]
    ts=sorted(set.intersection(*(set(x) for x in sheets)));assert len(ts)==445
    yield 'GeoTES',[tuple(d[t] for d in sheets) for t in ts],[700],raw_cells
    for kind,pat in [('horizontal','Temperature and velocity*.zip'),('radial','Copper-slag*.zip')]:
        with zipfile.ZipFile(next(S.glob(pat))) as z:
            for name in sorted(z.namelist()):
                if not name.endswith('.csv'):continue
                text=z.read(name).decode('latin1' if kind=='radial' else 'utf-8-sig')
                if kind=='radial':
                    assert 'Run:,R4,Topology:,Radial' in text[:100];text='\n'.join(text.splitlines()[2:]);cols=[f'T_{i} [ºC]' for i in range(1,7)];gs=[700,300];label='R4'
                else:cols=[f'$T_{i}$' for i in range(1,8)];gs=[700,560];label=Path(name).stem
                rows=[tuple(Decimal(row[k]) for k in cols) for row in csv.DictReader(io.StringIO(text))]
                yield label,rows,gs,0

def main():
    p=argparse.ArgumentParser();p.add_argument('--out',required=True,type=Path);p.add_argument('--grid',type=int,default=200);args=p.parse_args();root=Path(__file__).resolve().parents[1]
    # Independent integer-valued checks of the radical-sign primitive, plus
    # exact cancellation cases with nonsquare radicands.
    sign_checks=0
    for c,k,l,n,m in itertools.product(range(-6,7),range(-2,3),range(-2,3),range(5),range(5)):
        assert sign2(c,k,n*n,l,m*m)==sign(c+k*n+l*m);sign_checks+=1
    for c in range(-2,3):
        for n in range(2,50):
            for k in range(1,8):
                assert sign2(c,k,n,-1,k*k*n)==sign(c);sign_checks+=1
    rows=[];raw_cells=0
    for label,data,gs,n in read_records(root):
        raw_cells+=n
        scale=10**max(0,max(-x.as_tuple().exponent for row in data for x in row));values=[]
        for row in data:
            v=[]
            for x in row:
                num,den=x.as_integer_ratio();assert scale%den==0;v.append(num*(scale//den))
            values.append(tuple(v))
        for G in gs:
            g=G*scale;cnt=eq=0
            for row in values:
                assert all(0<=x<=g for x in row)
                for a,b in itertools.combinations(row,2):
                    v=check(a,b,g);assert v==predicate(a,b,g),('equality mismatch',label,a,b,g)
                    eq+=v;cnt+=1
            rows.append(dict(panel=label,G_C=G,pair_rows=cnt,equal_rows=eq));print(label,G,cnt,eq,flush=True)
    N=args.grid;eq=0
    for a in range(N+1):
        for b in range(N+1):
            v=check(a,b,N);assert v==predicate(a,b,N);eq+=v
    total=sum(r['pair_rows'] for r in rows);grid=(N+1)**2
    result=dict(status='PASS',scope='Exact rational trial-cap and midpoint feasibility; finite audit, not a continuum proof or physical certificate',recorded_pair_envelope_rows=total,recorded_equal_rows=sum(r['equal_rows'] for r in rows),grid_points=grid,grid_equal_rows=eq,equality_mismatches=0,exact_relative_cap_checks=total+grid,exact_additive_cap_checks=total+grid,exact_midpoint_exclusion_checks=total+grid,raw_xlsx_decimal_cell_checks=raw_cells,radical_sign_self_checks=sign_checks,rows=rows)
    args.out.parent.mkdir(parents=True,exist_ok=True);args.out.write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
if __name__=='__main__':main()
