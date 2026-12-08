"""Independent discrete structure checks and exact rational equality-locus approaches.
The equality locus itself is proved over real endpoints in the manuscript.
"""
from fractions import Fraction as F
from itertools import product,combinations
from pathlib import Path
import json,math,sys
import sympy as sp
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'interval_observations'))
from interval_recovery import feasible,free_radius,radius_bracket
from verify_sharp_and_benchmark import construct
from sharp_bracket import sharp_radius_bracket
H=sp.Matrix([[1,1,-1,-1],[1,-1,1,-1],[1,-1,-1,1]])
assert all(H[:,list(js)].det()!=0 for js in combinations(range(4),3))
q=sp.sqrt(10)/10;d=(1+sp.sqrt(10))/9
assert sp.simplify(q*(1+d)-d)==0
assert sp.simplify(9*d*d-(1+2*d))==0
m=F((10**12+math.isqrt(10*10**24))//9,10**12)
near=F(9,5)-F(1,10**8);counts={'predicted_equal':0,'predicted_strict':0,'scale_translation':0,'improved_bracket':0}
for mask in product((0,1),repeat=4):
    if not sum(mask):continue
    rho=[F(bit,sum(mask)) for bit in mask]
    for active in product((0,1),repeat=3):
        if not sum(active):continue
        for signs in product((-1,1),repeat=3):
            mu=[m*signs[i] if active[i] else F(0) for i in range(3)]
            pred=any(active[i] and active[j] and all(not mask[k] or signs[i]*H[i,k]==-signs[j]*H[j,k] for k in range(4)) for i,j in combinations(range(3),2))
            box=construct(mu,rho);rf=free_radius(box)
            assert feasible(box,F(9,5)*rf)
            actual=feasible(box,near*rf)
            assert actual== (not pred),(mask,active,signs,pred,actual)
            counts['predicted_equal' if pred else 'predicted_strict']+=1
            if signs==(1,1,1):
                lo,hi=sharp_radius_bracket(box,36);l0,h0=radius_bracket(box,36)
                assert lo<=h0 and l0<=hi and feasible(box,hi) and (lo==hi or not feasible(box,lo))
                assert hi-lo<=F(4,5)*rf/2**36
                counts['improved_bracket']+=1
                for scale in (F(10**40),F(1,10**40)):
                    z=[(scale*a+17,scale*b+17) for a,b in box]
                    assert feasible(z,near*rf*scale**2)==actual
                    assert feasible(z,F(9,5)*rf*scale**2)
                    counts['scale_translation']+=1
out={'status':'PASS','exact_symbolic_constants_and_three_column_determinants':True,'rational_center':str(m),'test_ratio':str(near),'counts':counts,'scope':'Finite approaches to the irrational equality locus; not exact evaluation of irrational endpoints. Proof in manuscript.'}
path=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).parent/'output'/'equality_audit.json';path.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
