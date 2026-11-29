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
 record={'path':str(p.relative_to(P)),'sha256':hashlib.sha256(p.read_bytes()).hexdigest()}
 if record not in inputs:inputs.append(record)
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

# Initial static acceleration factors and endpoint frozen-distance references.
absolute=[]
for row in rows:
 for case in row['preparations']:
  suffix={192:'',256:'_box',384:'_box384'}[row['L']]
  data=load('z05_d'+str(case['d0'])+suffix)
  prep=next(r for r in data['rows'] if r['test']=='preparation')
  end=next(r for r in data['rows'] if r['test']=='state' and abs(r['t']-24)<1e-9)
  d=case['current_distance'];R=[1.,4.];drop=.02
  qs=[4*math.pi*drop*R[i]*(1-R[1-i]/d)/(1-4/d**2) for i in range(2)]
  ms=[prep['M_body'][i]+qs[i]**2/(12*math.pi*R[i]) for i in range(2)]
  F=qs[0]*qs[1]/(4*math.pi*d*d)
  mb=[prep['M_body'][i]+prep['D_static_box'][i]**2/(12*math.pi*R[i]) for i in range(2)]
  mo=[prep['M_body'][i]+prep['D_static_infinite'][i]**2/(12*math.pi*R[i]) for i in range(2)]
  Af=[prep['box_force_ratio_to_open']*mo[i]/mb[i] for i in range(2)]
  raw=[end['G_from_a'+str(i+1)]/end['isolated_G'] for i in range(2)]
  lag=[F/ms[i]*d*d/(end['isolated_G']*prep['M_isolated'][1-i])*(d/case['frozen_distances'][i])**2 for i in range(2)]
  corrected=[raw[i]/Af[i] for i in range(2)]
  boost=math.prod(prep['D_static_box'])/math.prod(prep['D_static_infinite'])
  absolute.append(dict(L=row['L'],d0=case['d0'],intake_product_boost=boost,
   gradient_factor=prep['box_force_ratio_to_open']/boost,
   background_gradient_factor=1-4*math.pi*case['d0']**3/(3*row['L']**3),
   acceleration_factor=Af,raw_G=raw,divided_G=corrected,lagged_reference=lag,
   residual_percent=[100*(corrected[i]/lag[i]-1) for i in range(2)]))
out['absolute_acceleration_diagnostic']=absolute
out['background_factor_ratio_L384']=(1-4*math.pi*40**3/(3*384**3))/(1-4*math.pi*80**3/(3*384**3))
# A separately labeled synthetic cluster spot check, not frozen trajectory data.
import numpy as np
rng=np.random.default_rng(20261129);Ncluster=200;Rcluster=.004
positions=[]
while len(positions)<Ncluster:
 v=rng.uniform(-1,1,3)
 if np.linalg.norm(v)<1 and all(np.linalg.norm(v-p)>2*Rcluster for p in positions):positions.append(v)
X=np.array(positions);dist=np.linalg.norm(X[:,None,:]-X[None,:,:],axis=2)
inverse=np.zeros_like(dist);np.divide(1,dist,out=inverse,where=dist>0)
J=(inverse+np.eye(Ncluster)/Rcluster)/(4*math.pi)
charges=np.linalg.solve(J,np.ones(Ncluster))
zcluster=1e6;radii=np.full(Ncluster,Rcluster)
for iteration in range(20):
 jr=(inverse+np.diag(1/radii))/(4*math.pi)
 qr=np.linalg.solve(jr,np.ones(Ncluster))
 updated=Rcluster*np.sqrt(1+(1-(qr/(4*math.pi*Rcluster))**2)/zcluster)
 if np.max(abs(updated-radii))<1e-16:break
 radii=updated
cluster=dict(seed=20261129,N=Ncluster,R0=Rcluster,Rb=1,positions=X.tolist(),
 minimum_separation=float(dist[dist>0].min()),minimum_intake=float(charges.min()),
 held_Q_over_isolated=float(charges.sum()/(Ncluster*4*math.pi*Rcluster)),
 relaxed_zeta=zcluster,relaxed_Q_over_isolated=float(qr.sum()/(Ncluster*4*math.pi*Rcluster)),
 relaxed_stationarity_residual=float(np.max(abs((qr/(4*math.pi*Rcluster))**2+zcluster*(radii/Rcluster)**2-1-zcluster))),
 mean_field=1/(1+6/5*Ncluster*Rcluster),
 capacity_bound_ratio=1/(Ncluster*Rcluster),
 scope='Deterministic nonoverlapping monopole cluster, not baseline PDE data; mean field is approximate.')
density=1000.;r0=1e-15;Rb1=(3/(4*math.pi*density))**(1/3)
cluster['water_unity_shielding_radius_m']=math.sqrt(5*mp/(8*math.pi*density*r0))
cluster['water_1kg_radius_m']=Rb1
cluster['water_1kg_shielding']=8*math.pi/5*density/mp*r0*Rb1**2
cluster['water_1kg_gravitational_energy_fraction']=-3*G/(5*Rb1*c*c)
out['cluster_illustration']=cluster
print(json.dumps({'cluster_raw':cluster},indent=2))


# Published eccentricities rounded as declared; deterministic weak-field illustration.
# All fitting/strong-field assumptions are external to this arithmetic.
from fractions import Fraction
pulsars=[]
for name,estr,source in [('PSR B1913+16','0.61713','https://doi.org/10.3847/0004-637X/829/1/55'),
                         ('PSR J0737-3039A/B','0.08778','https://doi.org/10.1103/PhysRevX.11.041050')]:
 e=Fraction(estr);base=Fraction(15,8)*e*e*(4+e*e)/(96+292*e*e+37*e**4)
 cases=[]
 for a2 in (1,4):
  ratio=base*a2
  row={'coefficient_squared':a2,'zeta':0 if a2==1 else .5,'kappa':-1,
       'power_ratio_exact':str(ratio),'power_ratio':float(ratio),'power_percent':float(100*ratio)}
  if name=='PSR B1913+16':
   obs=Fraction('0.9983');sig=Fraction('0.0016');budget=obs+2*sig-1
   row.update(observed_ratio=float(obs),quoted_sigma=float(sig),
    additive_fixed_GR_sigma_residual=float((1+ratio-obs)/sig),
    positive_excess_budget_two_sigma=float(budget),
    qdot_suppression_for_two_sigma_budget=math.sqrt(float(ratio/budget)))
  else:
   scale=Fraction('0.00013')
   row.update(quoted_95_percent_precision=float(scale),power_over_quoted_precision=float(ratio/scale),
    qdot_suppression_for_quoted_precision=math.sqrt(float(ratio/scale)))
  cases.append(row)
 pulsars.append({'name':name,'eccentricity_decimal':estr,'eccentricity_exact':str(e),'source':source,'cases':cases})
out['pulsar_illustration']={'scope':'Retained weak-field total-intake monopole, additive GR quadrupole and unchanged Kepler energy/masses. Not a timing likelihood or calibrated strong-field prediction. The power budget uses the published central value plus two quoted sigma for B1913, and the quoted 95-percent precision scale (not a new one-sided fit) for J0737.',
 'ratio_formula':'(15/8)*A_squared*e^2*(4+e^2)/(96+292*e^2+37*e^4)',
 'quadrupole_source':'https://doi.org/10.1103/PhysRev.131.435','benchmarks':pulsars,
 'suppression_relation':'Power scales as Qdot^2: amplitude reduction required for a specified positive excess budget is sqrt(power_ratio/budget).',
 'strong_field_caveat':'Uniform-ball static shielding ~0.31 at compactness 0.17 and zeta=1/2 is an illustrative diagnostic, not a stellar charge or radiation calculation.'}

print(json.dumps(out,indent=2),flush=True)
if charges.min()<=0:raise ArithmeticError('Positive-intake cluster assumption failed')
(P/'calculations/static_collapse.json').write_text(json.dumps(out,indent=2)+'\n')
