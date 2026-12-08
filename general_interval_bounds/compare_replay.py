"""Compare reproducible scientific decisions, excluding wall-clock fields."""
import csv,json,sys
from pathlib import Path
reference=Path(__file__).parent/'output'; replay=Path(sys.argv[1])
a=json.loads((reference/'benchmark.json').read_text());b=json.loads((replay/'benchmark.json').read_text())
for key in ('seed','ordinary_queries','exact_pass','exact_fail','lp_disagreements','float_nine_disagreements','lp_stress_disagreements','float_nine_stress_disagreements','bound_audit'):
    assert a[key]==b[key],key
for x,y in zip(a['stress'],b['stress'],strict=True):
    for key in ('exponent','direction','radius','exact','lp','float_nine','lp_branches'): assert x[key]==y[key],(key,x,y)
with (reference/'ordinary_queries.csv').open() as f,(replay/'ordinary_queries.csv').open() as g:
    for x,y in zip(csv.DictReader(f),csv.DictReader(g),strict=True):
        for key in ('id','box','radius','exact','lp','float_nine','lp_branches'):assert x[key]==y[key],(key,x,y)
assert json.loads((reference/'equality_audit.json').read_text())==json.loads((replay/'equality_audit.json').read_text())
print('PASS: ordinary decisions, all stress outcomes, exact upper-bound cases, equality/scale/bracket checks and near-attainment certificates reproduced; timing and floating cap residuals excluded.')
