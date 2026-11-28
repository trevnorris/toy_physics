"""Deterministic frozen-data reductions; no evolution or force fitting.
Static division is a diagnostic. Geometry uses BOTH separation preparations.
SI examples identify model G,c,M with measured G, vacuum c, proton mass only
for illustration; CODATA 2022 central values, not model calibration.
"""
from pathlib import Path
import hashlib,json,math
P=Path(__file__).resolve().parents[1]
M=P/'evidence/research/pde_ledger_v3/_measurements'
inputs=[]
def load(name):
 p=M/('zero_pn_effective_wave_'+name+'.json')
 inputs.append({'path':str(p.relative_to(P)),'sha256':hashlib.sha256(p.read_bytes()).hexdigest()})
 return json.loads(p.read_text())
def norm(v):return math.sqrt(sum(x*x for x in v))
def distance(a,b):return norm([x-y for x,y in zip(a,b)])
rows=[]
for L,suffix in [(192,''),(256,'_box'),(384,'_box384')]:
 pair=[]
 for d in (40,80):
  data=load('z05_d'+str(d)+suffix)
  prep=next(r for r in data['rows'] if r['test']=='preparation')
  states=[r for r in data['rows'] if r['test']=='state']
  start=next(r for r in states if r['t']==0);end=next(r for r in states if abs(r['t']-24)<1e-9)
  assert data['config']['L']==L
  curr=distance(*end['X'])
  frozen=[distance(end['X'][i],start['X'][1-i]) for i in range(2)]
  pair.append({'d0':d,'current_distance':curr,'frozen_distances':frozen,
   'intake_end_over_start':[end['D'][i]/start['D'][i] for i in range(2)],
   'static_factor':prep['box_force_ratio_to_open'],
   'accelerations':[abs(x) for x in end['radial_acceleration']]})
 factor=pair[0]['static_factor']/pair[1]['static_factor']
 raw=[pair[0]['accelerations'][i]/pair[1]['accelerations'][i] for i in range(2)]
 geometry=[(pair[0]['current_distance']/pair[0]['frozen_distances'][i])**2/
           (pair[1]['current_distance']/pair[1]['frozen_distances'][i])**2 for i in range(2)]
 rows.append({'L':L,'preparations':pair,'static_factor_ratio':factor,'raw_ratio':raw,
              'collapsed_ratio':[x/factor for x in raw],'geometry_ratio_of_ratios':geometry})
# Open-static algebraic references at observed L=384 separations, held widths.
# q=J^{-1} DeltaPhi with monopole-mutual J, M_cmp=Mbody+D^2/(12*pi*rho*R*cs^2).
open_acc=[]
for case in rows[-1]['preparations']:
 d=case['current_distance'];rho=1.;drop=.02;cs=1.;radii=[1.,4.]
 q=[4*math.pi*drop*radii[i]*(1-radii[1-i]/d)/(1-4/d**2) for i in range(2)]
 masses=[(2*.5/3+4*1.5/3)*(2*math.pi*rho*drop**2)*R for R in radii]
 force=rho*q[0]*q[1]/(4*math.pi*d**2)
 open_acc.append([force/(masses[i]+rho*q[i]**2/(12*math.pi*radii[i]*cs**2)) for i in range(2)])
refs=[open_acc[0][i]/open_acc[1][i] for i in range(2)]
spread=[(max(r['collapsed_ratio'][i] for r in rows)-min(r['collapsed_ratio'][i] for r in rows))/
        (sum(r['collapsed_ratio'][i] for r in rows)/3)*100 for i in range(2)]
geom=rows[-1]['geometry_ratio_of_ratios']
adjusted=[refs[i]*geom[i] for i in range(2)]
G=6.67430e-11;mp=1.67262192595e-27;c=299792458.;h=6.62607015e-34
rg=G*mp/c**2;planck=math.sqrt(h/(2*math.pi)*G/c**3)
out={'scope':'Frozen-data algebraic diagnostic, not an evolved open-domain prediction; no new trajectories',
 'inputs':inputs,'rows':rows,'spread_percent_range_over_mean':spread,
 'open_static_references':refs,'collapsed_offset_percent':[100*(rows[-1]['collapsed_ratio'][i]/refs[i]-1) for i in range(2)],
 'geometry_adjusted_references':adjusted,
 'remaining_offset_percent':[100*(rows[-1]['collapsed_ratio'][i]/adjusted[i]-1) for i in range(2)],
 'carrier_equivalent_mass_error_percent':100*.0007550780084089048/(2/9),
 'si_illustration':{'source':'https://physics.nist.gov/cuu/pdf/wall_2022.pdf','adjustment':'CODATA 2022; central values',
 'G_SI':G,'proton_mass_kg':mp,'c_SI':c,'h_SI':h,'rim_half_radius_m':1.5*rg,'radius_over_planck_length':1.5*rg/planck,
 'femtometre_compactness':rg/1e-15,'femtometre_zeta':1e-15/rg-1,
 'equal_radius_d_over_R_at_v_over_c_001':2/(1.5*.01**2)}}
print(json.dumps(out,indent=2))
(P/'calculations/static_collapse.json').write_text(json.dumps(out,indent=2)+'\n')
