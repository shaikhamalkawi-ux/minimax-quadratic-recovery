"""Independent exact output and symbolic witness checks on source and synthetic boxes."""
from pathlib import Path
from fractions import Fraction as F
from zipfile import ZipFile
from xml.etree import ElementTree as ET
from itertools import permutations
from collections import Counter
import csv, json, random, hashlib
from equal_width_witness import certificate
from interval_recovery import H, feasible, component_ranges
BASE=Path(__file__).resolve().parents[1]
source=BASE/'source/paper_data_CEMCIEMAT.xlsx'
assert hashlib.md5(source.read_bytes()).hexdigest()=='c0d7ab0101e9ac37e202b947cc2c2f3e'
ns={'m':'http://schemas.openxmlformats.org/spreadsheetml/2006/main'}
profiles={}
with ZipFile(source) as z:
    for i,n in enumerate(('150_oct_25','400_dec_25','300_dec_25','150_jan_26'),1):
        d={}
        for r in ET.fromstring(z.read(f'xl/worksheets/sheet{i}.xml')).findall('.//m:sheetData/m:row',ns)[1:]:
            v={c.get('r').rstrip('0123456789'):c.findtext('m:v',namespaces=ns) for c in r}
            c,u=F(v['D']),F(v['E']);d[int(r.get('r'))]=(c-u,c+u)
        profiles[n]=d

def check(box):
    d=certificate(box)
    rf,rc=F(d['free_radius_exact']),F(d['single_state_radius_exact'])
    q=list(map(F,d['report_exact']));ranges=component_ranges(box)
    assert max(max(v-lo,hi-v) for v,(lo,hi) in zip(q,ranges))==rc
    assert d['all_state_coordinates_in_box'] and d['symbolic_contrasts_verified']
    assert feasible(box,rc) and not feasible(box,rc-rf/F(10**30))
    return d
rows=[]
with (BASE/'output/quartet_results.csv').open() as f:
    for r in csv.DictReader(f):
        box=[profiles[r['profile']][int(i)] for i in r['xlsx_rows'].split(';')];d=check(box)
        assert F(r['Rc_lower_exact'])<=F(d['cap_exact'])<=F(r['Rc_upper_exact'])
        rows.append({'profile':r['profile'],'lag':r['lag'],'start_index':r['start_index'],'certificate':d})
# Compare to the frozen specialized outputs (not merely the older brackets).
with (BASE/'output/equal_width_exact_results.csv').open() as f:
    frozen=list(csv.DictReader(f))
assert len(rows)==len(frozen)==1300
for r,t in zip(rows,frozen):
    assert (r['profile'],r['lag'],r['start_index'])==(t['profile'],t['lag'],t['start_index'])
    assert F(r['certificate']['cap_exact'])==F(t['Rc_exact'])
# Fresh random seed, offsets over several scales, degenerate center ties and signs.
rng=random.Random(12581206)
anchors=Counter();zero=0;cases=0
for i in range(2048):
    rho=F(rng.randint(1,100),rng.randint(1,100))*F(10)**rng.choice([-25,-5,0,5,25])
    offset=F(rng.randint(-100,100))*F(10)**rng.choice([-30,0,30])
    cs=[offset+rho*F(rng.randint(-100,100),rng.randint(1,100)) for _ in range(4)]
    if i%32==0:cs=[cs[0]]*4
    box=[(c-rho,c+rho) for c in cs];d=check(box);cases+=1;anchors[d['anchor_index_zero_based']]+=1
    zero+=d['free_radius_exact']==d['single_state_radius_exact']
# Full permutation invariance, including repeated centers and large translation.
perm_count=0
for centers in [(0,1,2,3),(3,3,3,3),(-1,0,1,0),(0,1,1,2),(10**40,10**40+1,10**40-1,10**40+2)]:
    box=[(F(c)-F(3,7),F(c)+F(3,7)) for c in centers];base=check(box)
    for p in permutations(range(4)):
        d=check([box[j] for j in p]);assert d['single_state_radius_exact']==base['single_state_radius_exact'];perm_count+=1
# Include precise pass/fail at threshold; reject unequal or nonpositive widths.
base=[('0','1')]*4;rc=F(certificate(base)['cap_exact'])
assert certificate(base,rc)['single_state_budget_pass']
assert not certificate(base,rc-F(1,10**60))['single_state_budget_pass']
invalid=0
for b in [[(0,1)]*3,[(0,0)]*4,[(0,1),(0,2),(0,1),(0,1)],[(1,0)]*4,[(0.,1.)]*4]:
    try:certificate(b)
    except (TypeError,ValueError):invalid+=1
assert invalid==5
out=BASE/'witness_output';out.mkdir(exist_ok=True)
with (out/'CIEMAT_exact_witnesses.jsonl').open('w') as f:
    for r in rows:f.write(json.dumps(r,separators=(',',':'))+'\n')
result={'status':'PASS','source_cases':len(rows),'fresh_synthetic_cases':cases,'permutation_cases':perm_count,'total_exact_witnesses_checked':len(rows)+cases+perm_count,'source_frozen_radius_agreement':len(rows),'synthetic_zero_premium':zero,'synthetic_anchor_counts':dict(anchors),'exact_at_and_below_threshold_oracle_checks':2*(len(rows)+cases+perm_count),'invalid_cases_rejected':invalid,'scope':'Exact symbolic feasibility and cap checks, not independent true-temperature accuracy or human peer review.'}
(out/'witness_qa.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
