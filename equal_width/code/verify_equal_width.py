from pathlib import Path
import sys,json,csv,random,itertools,hashlib,statistics
from fractions import Fraction as F
from zipfile import ZipFile
from xml.etree import ElementTree as ET
from equal_width import exact_equal_width_radii
from interval_recovery import H,feasible_signs,free_radius
BASE=Path(__file__).resolve().parents[1]; OUT=BASE/'output'
# Cross-check every actual data quartet against previously frozen generic solver brackets.
ns={'m':'http://schemas.openxmlformats.org/spreadsheetml/2006/main'}
profiles={}
with ZipFile(BASE/'source/paper_data_CEMCIEMAT.xlsx') as z:
 for j,n in enumerate(('150_oct_25','400_dec_25','300_dec_25','150_jan_26'),1):
  rows={}
  for r in ET.fromstring(z.read(f'xl/worksheets/sheet{j}.xml')).findall('.//m:sheetData/m:row',ns)[1:]:
   vals={c.get('r').rstrip('0123456789'):c.findtext('m:v',namespaces=ns) for c in r};v,u=F(vals['D']),F(vals['E']);rows[int(r.get('r'))]=(v-u,v+u)
  profiles[n]=rows
records=[]
with (OUT/'quartet_results.csv').open() as f:
 for row in csv.DictReader(f):
  box=[profiles[row['profile']][int(i)] for i in row['xlsx_rows'].split(';')];rf,rc=exact_equal_width_radii(box);assert rf==F(row['Rf_exact']);assert F(row['Rc_lower_exact'])<=rc<=F(row['Rc_upper_exact']);assert feasible_signs(box,rc) is not None;assert feasible_signs(box,rc-F(1,10**30)*rf) is None
  cc=F(row['center_cap_exact']); assert cc>=rc
  records.append({'profile':row['profile'],'lag':int(row['lag']),'start_index':int(row['start_index']),'Rf_exact':str(rf),'Rc_exact':str(rc),'ratio':float(rc/rf),'center_cap_reduction_pct':float(100*(cc-rc)/cc),'center_cap_saving_K2':float(cc-rc)})
with (OUT/'equal_width_exact_results.csv').open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=records[0]);w.writeheader();w.writerows(records)
# Exact generic predicate, independently implemented in original R124 code, at/strictly below analytic threshold.
rng=random.Random(124125); count=0; eq=0; zero_premium=0; max_ratio=F(0); checks=0
for i in range(4096):
 # Vary contrasts by sampling arbitrary centers; also emphasize small offsets relative to widths.
 rho=F(rng.randint(1,50),rng.randint(1,20));cs=[F(rng.randint(-100,100),rng.randint(1,20))*rho/(1 if i%3==0 else 10 if i%3==1 else 100) for _ in range(4)]
 if i%64==0:cs=[cs[0]]*4
 box=[(c-rho,c+rho) for c in cs];rf,rc=exact_equal_width_radii(box); assert rf==free_radius(box);assert rf<=rc<=F(3,2)*rf;assert (rc==F(3,2)*rf)==(len(set(cs))==1)
 assert feasible_signs(box,rc) is not None; assert feasible_signs(box,rc-F(1,10**30)*rf) is None
 eq+=rc==F(3,2)*rf;zero_premium+=rc==rf;max_ratio=max(max_ratio,rc/rf);count+=1;checks+=5
# Exact translation/scale/permutation metamorphic tests on 16 rational base cases.
inv=0
for i in range(16):
 rho=F(i+1,11);cs=[F(rng.randrange(-20,21),7) for j in range(4)];box=[(c-rho,c+rho) for c in cs];rf,rc=exact_equal_width_radii(box)
 for a,b in [(F(1,10**30),F(10**40)),(F(10**30),F(-10**40)),(F(7,3),F(0)),(F(-5,7),F(13))]:
  perm=list(range(4));rng.shuffle(perm);new=[tuple(sorted((a*box[j][0]+b,a*box[j][1]+b))) for j in perm];assert exact_equal_width_radii(new)==(a*a*rf,a*a*rc);inv+=1
bad=0
for b in [[(0,1),(0,2),(0,1),(0,1)],[(0,0)]*4,[(0,1)]*3,[(1,0)]*4]:
 try:exact_equal_width_radii(b)
 except ValueError:bad+=1
assert bad==4
def stats(rr):return {'n':len(rr),'median_ratio':statistics.median(x['ratio'] for x in rr),'max_ratio':max(x['ratio'] for x in rr),'median_center_cap_reduction_pct':statistics.median(x['center_cap_reduction_pct'] for x in rr),'min_center_cap_reduction_pct':min(x['center_cap_reduction_pct'] for x in rr),'max_center_cap_reduction_pct':max(x['center_cap_reduction_pct'] for x in rr),'median_center_cap_saving_K2':statistics.median(x['center_cap_saving_K2'] for x in rr),'max_center_cap_saving_K2':max(x['center_cap_saving_K2'] for x in rr)}
r={'real_quartets_exact_formula_vs_generic_bracket':len(records),'real_quartets_exact_threshold_checks':2*len(records),'synthetic_equal_width_boxes':count,'synthetic_checks':checks,'synthetic_equality_count':eq,'synthetic_zero_premium_count':zero_premium,'max_synthetic_ratio':str(max_ratio),'scale_translation_permutation_cases':inv,'invalid_inputs_rejected':bad,'all':stats(records),'primary':stats([x for x in records if x['lag']==1]),'per_profile':{n:stats([x for x in records if x['profile']==n]) for n in profiles},'proof_status':'Analytic candidate; tests support implementation, not proof or global novelty. No physical truth validation.'}
(OUT/'equal_width_validation.json').write_text(json.dumps(r,indent=2)+'\n');print(json.dumps(r,indent=2))
