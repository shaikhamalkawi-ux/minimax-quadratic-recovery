"""Construct an attaining report and exact radical witness for R125 equal-width boxes.

Rational endpoints only. The output report and optimal radius are rational; the
attaining input can be algebraic. A state coordinate is a rational constant plus
at most two signed square roots. No floating-point feasibility assertion is made.
"""
from fractions import Fraction as F
from equal_width import exact_equal_width_radii
from interval_recovery import H, validated_box, component_ranges, root_sum_sign, rational
import argparse, json
from pathlib import Path


def certificate(intervals, budget=None):
    box=validated_box(intervals)
    rf,rc=exact_equal_width_radii(box)
    c=[(a+b)/2 for a,b in box]
    mu=[sum(h*x for h,x in zip(row,c)) for row in H]
    ranges=component_ranges(box)
    # Closest permitted positive magnitude after reflecting each center.
    rad=tuple(max(m*m,16*(hi-rc),F(0)) for m,(_,hi) in zip(mu,ranges))
    signs=tuple(-1 if m<0 else 1 for m in mu)
    report=tuple(p/16 for p in rad)
    assert all(lo<=v<=hi for v,(lo,hi) in zip(report,ranges))
    cap=max(max(v-lo,hi-v) for v,(lo,hi) in zip(report,ranges))
    assert cap==rc
    # a_j = lower_j - (H^T Y)_j/4. Choose largest a_j exactly.
    def terms(j,k):
        return [(F(H[i][j]-H[i][k],4)*signs[i],rad[i]) for i in range(3) if H[i][j]!=H[i][k]]
    k=0
    for j in range(1,4):
        if root_sum_sign(box[j][0]-box[k][0],terms(k,j))>0:k=j
    # t_j = lower_k + ((H^T Y)_j-(H^T Y)_k)/4.
    # Two distinct columns of H differ in exactly two positions.
    state=[]
    for j,(lo,hi) in enumerate(box):
        ts=terms(j,k);assert len(ts)<=2
        assert root_sum_sign(box[k][0]-lo,ts)>=0
        assert root_sum_sign(hi-box[k][0],[(-v,a) for v,a in ts])>=0
        state.append({'constant':str(box[k][0]),'radicals':[{'coefficient':str(v),'radicand':str(a)} for v,a in ts]})
    # Verify the symbolic contrast identity using rational coefficients, not
    # evaluation of the radical values. H*1=0, H*H^T=4I.
    for i in range(3):
        assert sum(H[i])==0
        for l in range(3):
            coef=sum(F(H[i][j]*(H[l][j]-H[l][k]),4)*signs[l] for j in range(4))
            assert coef==(signs[l] if i==l else 0)
    result={'intervals':[[str(a),str(b)] for a,b in box],
            'free_radius_exact':str(rf),'single_state_radius_exact':str(rc),
            'single_state_ratio_exact':str(rc/rf),'report_exact':[str(v) for v in report],
            'cap_exact':str(cap),'attaining_state_exact':state,
            'anchor_index_zero_based':k,'all_state_coordinates_in_box':True,
            'symbolic_contrasts_verified':True,
            'scope':'Equal positive half-width intervals; three balanced quadratic contrasts; maximum norm. State coordinates are exact sums of radicals, not rounded numbers.'}
    if budget is not None:
        budget=rational(budget)
        result.update(requested_budget_exact=str(budget),single_state_budget_pass=budget>=rc)
    return result


def main():
    p=argparse.ArgumentParser(description=__doc__)
    g=p.add_mutually_exclusive_group(required=True)
    g.add_argument('--demo',action='store_true');g.add_argument('--input',type=Path)
    a=p.parse_args()
    data={'intervals':[['0','1']]*4,'budget':'3/16'} if a.demo else json.loads(a.input.read_text())
    print(json.dumps(certificate(data['intervals'],data.get('budget')),indent=2))
if __name__=='__main__':main()
