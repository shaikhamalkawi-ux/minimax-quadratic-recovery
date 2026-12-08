from pathlib import Path
import sys, csv, json, hashlib, itertools, math, statistics, datetime, collections, platform
from fractions import Fraction as F
from zipfile import ZipFile
from xml.etree import ElementTree as ET
import numpy as np
from scipy.optimize import linprog
import scipy
BASE=Path(__file__).resolve().parents[1]; SRC=BASE/'source'; OUT=BASE/'output'; OUT.mkdir(exist_ok=True)
sys.path.insert(0,str(Path(__file__).parent/'general_interval_bounds'))
from sharp_bracket import sharp_radius_bracket
from interval_recovery import H,AXES,component_ranges,feasible_signs,free_radius,_linear_range
N={'m':'http://schemas.openxmlformats.org/spreadsheetml/2006/main'}
SHEETS=['150_oct_25','400_dec_25','300_dec_25','150_jan_26']
def hash_file(p,algo='sha256'):return hashlib.new(algo,p.read_bytes()).hexdigest()
assert hash_file(SRC/'paper_data_CEMCIEMAT.xlsx','md5')=='c0d7ab0101e9ac37e202b947cc2c2f3e'
assert hash_file(SRC/'HYME.csv','md5')=='192079b910c1ab4b3ef021b14c3e7bd2'
profiles={}; source_audit={}; refrows=[]
with ZipFile(SRC/'paper_data_CEMCIEMAT.xlsx') as z:
 assert z.testzip() is None
 assert [s.get('name') for s in ET.fromstring(z.read('xl/workbook.xml')).findall('m:sheets/m:sheet',N)][:4]==SHEETS
 for i,name in enumerate(SHEETS,1):
  rows={}; discrepancies=[]
  for r in ET.fromstring(z.read(f'xl/worksheets/sheet{i}.xml')).findall('.//m:sheetData/m:row',N)[1:]:
   vals={c.get('r').rstrip('0123456789'):c.findtext('m:v',namespaces=N) for c in r}
   a,b,c,d,u=[F(vals[k]) for k in 'ABCDE']; assert u>0
   key=round(a*10000); assert key not in rows; rows[key]=(a,b,c,d,u,int(r.get('r')))
   discrepancies.append(abs(b-c-d))
   # TC coordinates and readings belong to independent columns, not the fibre row.
   p,t=('F','G') if i in (1,4) else ('G','H')
   if vals.get(p) is not None and vals.get(t) is not None: refrows.append((name,str(F(vals[p])),str(F(vals[t]))))
  profiles[name]=rows
  source_audit[name]={'rows':len(rows),'U_values':[str(u) for u in sorted(set(v[4] for v in rows.values()))], 'max_cached_correction_residual':float(max(discrepancies)), 'distance_range_m':[float(min(v[0] for v in rows.values())),float(max(v[0] for v in rows.values()))],'correction_min_max_C':[float(min(v[2] for v in rows.values())),float(max(v[2] for v in rows.values()))]}
keys=sorted(set.intersection(*(set(x) for x in profiles.values())));assert all(b-a==52 for a,b in zip(keys,keys[1:]));spread=max(max(profiles[s][k][0] for s in SHEETS)-min(profiles[s][k][0] for s in SHEETS) for k in keys);assert spread<=F(2,100000)
source_audit['common_support']={'n':len(keys),'range_m':[keys[0]/10000,keys[-1]/10000],'max_coordinate_spread_m':float(spread),'step_m':.0052}
with (SRC/'HYME.csv').open() as f:
 r=csv.DictReader(f);ch=r.fieldnames[1:];c=collections.Counter();dates=[]
 for row in r:
  dates.append(datetime.datetime.fromisoformat(row['Timestamp']));c.update(k for k in ch if row[k] and row[k].lower() not in ['nan','na'])
 source_audit['HYME']={'rows':len(dates),'nonmissing':dict(c),'first':dates[0].isoformat(),'last':dates[-1].isoformat(),'gaps_gt_200s':sum((b-a).total_seconds()>200 for a,b in zip(dates,dates[1:])),'nonincreasing':sum(b<=a for a,b in zip(dates,dates[1:])), 'admission':'HOLD for uncertainty boxes: no channel-level U in CSV; degraded F8_5wl, outside F8_11wl, undocumented F8_9wl/10wl excluded from prospective spatial tests'}
source_audit['raw_source_hashes']={p.name:{'sha256':hash_file(p),'md5':hash_file(p,'md5')} for p in SRC.iterdir()}
source_audit['thermocouple_reference_counts']={n:sum(r[0]==n for r in refrows) for n in SHEETS};source_audit['thermocouple_status']='HOLD for truth validation: source position correspondence and uncertainty not established; sheet columns not rowwise paired'
(OUT/'source_audit.json').write_text(json.dumps(source_audit,indent=2)+'\n')
def contrast(t):return tuple(sum(a*b for a,b in zip(h,t)) for h in H)
def Q(t):return tuple(a*a/16 for a in contrast(t))
def cap(q,ranges):return max(max(abs(z-a),abs(z-b)) for z,(a,b) in zip(q,ranges))
def q_member(raw,box):
 m=tuple(abs(x) for x in contrast(raw));proj=[_linear_range(tuple(sum(n[i]*H[i][j] for i in range(3)) for j in range(4)),box) for n in AXES]
 for sg in itertools.product((1,-1),repeat=3):
  y=[s*v for s,v in zip(sg,m)]
  if all(lo<=sum(a*b for a,b in zip(n,y))<=hi for n,(lo,hi) in zip(AXES,proj)):return True
 return False
# Separate LP oracle in centered original coordinates, scaled to a common magnitude.
HA=np.array(H,dtype=float)
def lp_oracle(box,ranges,r):
 centers=np.array([float((a+b)/2) for a,b in box]); widths=np.array([float((b-a)/2) for a,b in box]); mu=HA@centers
 alpha=np.sqrt([float(16*max(F(0),hi-r)) for lo,hi in ranges]); beta=np.sqrt([float(16*(lo+r)) for lo,hi in ranges]);scale=max(1.,np.max(widths),np.max(np.abs(mu)),np.max(beta))
 # detect budget below free radius exactly outside LP, not counted as independent LP call
 if any(hi-lo>2*r for lo,hi in ranges):return 'BELOW_FREE',None,0
 for sg in itertools.product((1,-1),repeat=3):
  s=np.array(sg); l=np.where(s>0,alpha,-beta);u=np.where(s>0,beta,-alpha)
  result=linprog(np.zeros(4),A_ub=np.vstack((HA,-HA)),b_ub=np.r_[(u-mu)/scale,(mu-l)/scale],bounds=[(-w/scale,w/scale) for w in widths],method='highs',options={'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9})
  if result.success:return 'FEASIBLE',centers+scale*result.x,0
  if result.status!=2:return 'SOLVER_ERROR',None,int(result.status)
 return 'INFEASIBLE',None,0
cells=collections.defaultdict(list); lp=[]; data=[]; decisions=[F(1),F(21,20),F(11,10),F(5,4),F(3,2)]
for name in SHEETS:
 for lag,step in [(1,4),(48,16),(96,16),(192,16)]:
  starts=list(range(0,len(keys)-3*lag,step)); lp_starts={starts[0],starts[len(starts)//2],starts[-1]}
  for start in starts:
   ks=[keys[start+i*lag] for i in range(4)]; rr=[profiles[name][k] for k in ks]; raw=tuple(v[1] for v in rr); corrected=tuple(v[3] for v in rr); box=tuple((v[3]-v[4],v[3]+v[4]) for v in rr);ranges=component_ranges(box);rf=free_radius(box); assert rf>0
   lo,hi=sharp_radius_bracket(box,24); assert hi-lo<=F(4,5)*rf/F(2**24);assert feasible_signs(box,hi) is not None;assert lo==hi or feasible_signs(box,lo) is None
   cc=cap(Q(corrected),ranges);rawcap=cap(Q(raw),ranges);assert cc>=lo
   row={'profile':name,'lag':lag,'start_index':start,'distance_keys':';'.join(map(str,ks)),'xlsx_rows':';'.join(str(v[5]) for v in rr),'Rf_exact':str(rf),'Rc_lower_exact':str(lo),'Rc_upper_exact':str(hi),'center_cap_exact':str(cc),'raw_cap_exact':str(rawcap),'ratio_lo':float(lo/rf),'ratio_hi':float(hi/rf),'center_cap_over_Rc_lo':float(cc/hi),'center_cap_over_Rc_hi':float(cc/lo),'center_cap_saving_lower_K2':float(cc-hi),'center_cap_saving_upper_K2':float(cc-lo),'raw_vector_in_K':all(a<=x<=b for x,(a,b) in zip(raw,box)),'raw_Q_in_QK':q_member(raw,box),'raw_corrected_Q_difference_K2':float(max(abs(a-b) for a,b in zip(Q(raw),Q(corrected))))}
   for d in decisions:row['pass_'+str(d)]=feasible_signs(box,d*rf) is not None
   data.append(row);cells[(name,lag)].append(row)
   if start in lp_starts:
    for label,budget in [('free',rf),('below',F(99,100)*lo),('above',F(100001,100000)*hi),('sharp',F(9,5)*rf)]:
     exact=feasible_signs(box,budget) is not None;state,wit,err=lp_oracle(box,ranges,budget);numeric=state=='FEASIBLE';delta=None;boxex=None
     if wit is not None:
      cq=(HA@wit)**2/16; delta=max(max(abs(float(a)-v),abs(float(b)-v)) for (a,b),v in zip(ranges,cq))-float(budget);boxex=max(0.,max(max(float(a)-v,v-float(b)) for (a,b),v in zip(box,wit)))
     lp.append({'profile':name,'lag':lag,'start_index':start,'budget':label,'exact_pass':exact,'LP_status':state,'agreement':exact==numeric,'witness_cap_excess_K2':delta,'witness_box_excess_K':boxex,'solver_error':err})
  print(name,lag,len(starts),flush=True)
def writecsv(p,rows):
 with p.open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
writecsv(OUT/'quartet_results.csv',data);writecsv(OUT/'lp_audit.csv',lp)
def summarize(rows):
 return {'n':len(rows),'free_optimal_single_state':sum(x['pass_1'] for x in rows),'Rc_Rf_median_lower':statistics.median(x['ratio_lo'] for x in rows),'Rc_Rf_max_lower':max(x['ratio_lo'] for x in rows),'Rc_Rf_max_upper':max(x['ratio_hi'] for x in rows),'center_cap_over_Rc_median_lower':statistics.median(x['center_cap_over_Rc_lo'] for x in rows),'center_cap_over_Rc_max_lower':max(x['center_cap_over_Rc_lo'] for x in rows),'median_center_cap_saving_lower_K2':statistics.median(x['center_cap_saving_lower_K2'] for x in rows),'max_center_cap_saving_lower_K2':max(x['center_cap_saving_lower_K2'] for x in rows),'strict_center_cap_improvement_certified':sum(F(x['center_cap_exact'])>F(x['Rc_upper_exact']) for x in rows),'raw_vector_in_K':sum(x['raw_vector_in_K'] for x in rows),'raw_Q_in_QK':sum(x['raw_Q_in_QK'] for x in rows),'raw_vector_out_Q_in':sum(not x['raw_vector_in_K'] and x['raw_Q_in_QK'] for x in rows),'raw_corrected_Q_difference_max_K2':max(x['raw_corrected_Q_difference_K2'] for x in rows),'budget_pass_counts':{str(d):sum(x['pass_'+str(d)] for x in rows) for d in decisions}}
summary={'scope':'conditional Cartesian boxes based on reported U(k=2); descriptive dependent profile quartets; no physical hard bound or true-state claim','overall':summarize(data),'primary':summarize([x for x in data if x['lag']==1]),'by_profile_scale':{n+'_'+str(lag):summarize(rows) for (n,lag),rows in cells.items()},'by_profile':{n:summarize([x for x in data if x['profile']==n]) for n in SHEETS},'lp':{'n_queries':len(lp),'below_free_short_circuit':sum(x['LP_status']=='BELOW_FREE' for x in lp),'actual_LP_queries':sum(x['LP_status']!='BELOW_FREE' for x in lp),'disagreements':sum(not x['agreement'] for x in lp),'solver_errors':sum(x['solver_error']!=0 for x in lp),'max_witness_cap_excess_K2':max(0.,max(x['witness_cap_excess_K2'] for x in lp if x['witness_cap_excess_K2'] is not None)),'max_witness_box_excess_K':max(x['witness_box_excess_K'] for x in lp if x['witness_box_excess_K'] is not None)},'env':{'python':platform.python_version(),'numpy':np.__version__,'scipy':scipy.__version__},'protocol_sha256':hash_file(BASE/'PROTOCOL.md')}
(OUT/'summary.json').write_text(json.dumps(summary,indent=2)+'\n'); print(json.dumps({k:summary[k] for k in ('overall','primary','by_profile','lp')},indent=2))
