#!/usr/bin/env python3
"""B2 measurements, convergence comparisons and figure; no physics assertions."""
import argparse,json
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import leggauss
from path_b_b2_common import BASE,state,read_b1,SELECTION,emit,encode

def load(root,name):return json.loads((root/(name+'.json')).read_text())
def compact(row):return {k:v for k,v in row.items() if k not in ('r','y_scaled','y_augmented_scaled','exterior','independent')}
def maxabs(values):return float(max(abs(x) for x in values))
def endpoint_diagnostics(path,h,Z):
 data=np.load(path);psi=data['psi'];p=data['p'];er=data['er'];ez=data['ez'];tz=data['tz']
 nz=psi.shape[2];z=(np.arange(nz)-nz/2+.5)*h;q=-2*np.imag(psi.conj()*p)
 centers=[float(np.sum(qj*z[None,:])/np.sum(qj)) if np.sum(qj) else None for qj in q]
 # Independent continuum surface quadrature, not defined as Praw-Pimproved.
 azrad=(tz[-1,:-1]+tz[-1,1:]+tz[-2,:-1]+tz[-2,1:])/(4*h)
 radial=float(np.sum(azrad*er[-1,1:-1]))
 caps=float(np.sum(tz[:-1,-1]*ez[:-1,-1]-tz[:-1,0]*ez[:-1,0])/h)
 return {'species_charge_centers':centers,'surface_integral_a_z_pi_dot_n':radial+caps,
  'radial_surface':radial,'axial_caps':caps,
  'qualification':'Independent midpoint boundary quadrature on the matter-domain surface; gauge boundary half-cell strips add O(h/R) quadrature error.'}
def cylinder_tail(row,h,R,Z,v):
 # Far-zone tail outside a centered lab cylinder, transformed rest Coulomb F.
 # Half-cell offsets describe the gauge domain approximately; both conventions
 # are reported to expose the boundary-location discretization uncertainty.
 mu,ww=leggauss(1200);gamma=1/np.sqrt(1-v*v);C=row['alpha']*(row['Qp_hat']-row['Qm_hat'])/(4*np.pi)
 out=[]
 for offset in [0.,h/2]:
  rb=np.minimum((R+offset)/np.sqrt(1-mu*mu),gamma*(Z+offset)/np.abs(mu))
  E=gamma*C*C/(2*row['alpha'])*2*np.pi*np.sum(ww*(1+v*v*(1-2*mu*mu))/rb)
  P=gamma*v*C*C/row['alpha']*2*np.pi*np.sum(ww*(1-mu*mu)/rb)
  out.append({'boundary_offset':offset,'E_tail':float(E),'P_tail':float(P)})
 return out

def analyze(cfg):
 root=Path(cfg['root']);out={'base_commit':BASE,'physics_target_assertions':0}
 states={n:state(n) for n in SELECTION};selection=[]
 # Archived B1 neighboring equilibria only: never call a B1 solver.
 branch_files={'neutral':['neutral_up','neutral_down'],
  'charged':['charged_up','charged_core'],'high_em':['charged_core'],
  'secondary_neutral':['secondary_up','secondary_down'],
  'secondary_charged':['secondary_charged_up','secondary_charged_core']}
 for n,row in states.items():
  record={k:row[k] for k in ['state_id','eta','alpha','wp','wm','Qp_hat','Qm_hat','Q_hat','E_hat','E_over_Q_hat','R_rms','R_wall','f_EM','source']}
  if n in branch_files:
   pool=[]
   for file in branch_files[n]:
    for j,x in enumerate(read_b1(file)['rows']):
     if x['status']==0 and (n!='high_em' or x['fp0']<1.99):pool.append((x['wp'],x['Q_hat'],file,j))
   unique={x[0]:x for x in pool};near=sorted(unique.values(),key=lambda x:abs(x[0]-row['wp']))[:3]
   coeff=np.polynomial.polynomial.polyfit(np.array([x[0] for x in near])-row['wp'],[x[1] for x in near],2)
   record.update({'archived_B1_dQ_dw_quadratic':float(coeff[1]),'archived_B1_neighbors':near,
    'local_E_Q_curvature_from_first_law':float(1/coeff[1])})
  selection.append(record)
 out['selection']=selection
 boost=load(root,'boost')['rows'];out['boost']=[]
 for b in boost:
  row=b['state'];main=b['main'];ref=b['refinement'];name=row['state_id'];E=row['E_hat']
  errs=[abs(x['E']-y['E'])/E for x,y in zip(main['boosted_sectors'],ref['boosted_sectors'])]
  perrs=[abs(x['inertia']-y['inertia'])/E for x,y in zip(main['boosted_sectors'],ref['boosted_sectors'])]
  entry={'state':name,'f_EM':row['f_EM'],'E_rest':E,'rest_sectors':main['rest_sectors'],'ratios':main['ratios'],
   'max_energy_refinement_relative':max(errs),'max_inertia_refinement_relative':max(perrs),
   'max_E_Lorentz_relative':maxabs(x['E_over_gamma_Erest']-1 for x in main['ratios']),
   'max_P_Lorentz_relative':maxabs(x['P_over_gamma_v_Erest']-1 for x in main['ratios'])}
  out['boost'].append(entry)
 uniform=load(root,'uniform')['rows'];out['uniform']=[]
 for name in states:
  rr=[x for x in uniform if x['state_id']==name and not x['fixed_frequency_ablation']]
  ab=next(x for x in uniform if x['state_id']==name and x['fixed_frequency_ablation'])
  row=states[name]
  out['uniform'].append({'state':name,'max_E_scale_residual':maxabs(x['E_over_A_Eflat']-1 for x in rr),
   'max_radius_scale_residual':maxabs(x['R_over_Rflat_div_B']-1 for x in rr),
   'max_frequency_scale_residual':maxabs(x['wp_over_A_wpflat']-1 for x in rr),
   'max_fEM_difference':maxabs(x['f_EM_minus_flat'] for x in rr),
   'ablation_Qp_relative_change':ab['Qp_hat']/row['Qp_hat']-1,
   'ablation_Qm_relative_change':ab['Qm_hat']/row['Qm_hat']-1 if row['Qm_hat'] else None,
   'ablation_E_scale_residual':ab['E_over_A_Eflat']-1,'ablation_radius_scale_residual':ab['R_over_Rflat_div_B']-1})
 grav=[]
 for fn in ['gravity_primary','gravity_secondary','gravity_mild']:grav.extend(load(root,fn)['rows'])
 out['gravity']=[compact(x) for x in grav];out['gravity_limits']=[]
 for name in states:
  rr=sorted([x for x in grav if x['state_id']==name],key=lambda x:x['kappa']);small=rr[:3]
  cf=np.polynomial.polynomial.polyfit([x['kappa'] for x in small],[x['ADM_over_Eflat'] for x in small],2)
  out['gravity_limits'].append({'state':name,'M_over_Eflat_kappa_zero_fit':cf[0],'linear_binding_slope':cf[1],
   'max_Komar_ratio_error':maxabs(x['Komar_over_ADM']-1 for x in rr),
   'minimum_F':min(x['minimum_F'] for x in rr),'minimum_center_lapse':min(x['center_lapse'] for x in rr),
   'max_RN_fit_M_relative':maxabs(x['exterior']['fitted_M']/x['M_ADM']-1 for x in rr),
   'max_RN_lapse_constraint':max(x['exterior']['lapse_squared_minus_F_max'] for x in rr)})
 out['gravity_checks']=[];out['excluded_numerical_trials']=[]
 for fn in ['gravity_checks','gravity_mild_checks']:
  for row in load(root,fn)['rows']:
   if row['status']:
    out['excluded_numerical_trials'].append({'source':fn,'state':row['state_id'],'kappa':row['kappa'],'R':row['R'],'status':row['status'],'nodes':row['nodes'],'max_collocation_residual':row['max_collocation_residual']});continue
   main=next(x for x in grav if x['state_id']==row['state_id'] and x['kappa']==row['kappa'])
   rec={'state':row['state_id'],'kappa':row['kappa'],'R':row['R'],'M_ADM':row['M_ADM'],'M_Komar':row['M_Komar'],
    'ADM_relative_to_R50':row['M_ADM']/main['M_ADM']-1,'independent':[]}
   for ind in row.get('independent',[]):
    rec['independent'].append({**{k:v for k,v in ind.items() if k not in ('r','y_augmented_scaled')},
     'ADM_relative_error':ind['M_ADM']/row['M_ADM']-1,'Komar_relative_error':ind['M_Komar']/row['M_Komar']-1})
   out['gravity_checks'].append(rec)
 for ind in load(root,'saved_checks')['rows']:
  row=next(x for x in grav if x['state_id']==ind['state_id'] and x['kappa']==ind['kappa'])
  out['gravity_checks'].append({'state':ind['state_id'],'kappa':ind['kappa'],'R':ind['R'],'M_ADM':row['M_ADM'],
   'M_Komar':row['M_Komar'],'ADM_relative_to_R50':0.,'independent':[{**{k:v for k,v in ind.items() if k not in ('r','y_augmented_scaled')},
   'ADM_relative_error':ind['M_ADM']/row['M_ADM']-1,'Komar_relative_error':ind['M_Komar']/row['M_Komar']-1}]})
 first=[]
 for fn in ['firstlaw','firstlaw_limits','uniform_ray']:first.extend(load(root,fn)['rows'])
 out['first_law']=[]
 for name,row in states.items():
  for k in [1e-6,.001,.03,'uniform']:
   rr=[x for x in first if x['state_id']==name and ((k=='uniform' and x['mode']=='uniform') or (x['mode']=='gravity' and x['kappa']==k))]
   rr=sorted(rr,key=lambda x:x['Qp_hat']+x['Qm_hat']);left,right=rr[0],rr[-1]
   center=rr[1] if k=='uniform' else next(x for x in grav if x['state_id']==name and x['kappa']==k)
   energy='E_coordinate_matter' if k=='uniform' else 'M_ADM'
   dE=right[energy]-left[energy];dqp=right['Qp_hat']-left['Qp_hat'];dqm=right['Qm_hat']-left['Qm_hat']
   ratio=dE/(center['wp']*dqp+center['wm']*dqm)
   wdiff=((right['wp']-left['wp'])*row['Qp_hat']+(right['wm']-left['wm'])*row['Qm_hat'])/row['Q_hat']
   out['first_law'].append({'state':name,'kappa':k,'ratio':ratio,'delta_E':dE,'delta_Qp':dqp,'delta_Qm':dqm,
    'ray_E_Q_curvature':wdiff/(dqp+dqm),'ray_dQ_dweighted_frequency':(dqp+dqm)/wdiff})
 out['PDE']=[]
 for fn in cfg['pde_jobs']:
  pde=load(root,fn);row=pde['source_state'];c=pde['config'];ss=pde['summary'];l=c['lattice']
  rec={'job':fn,'state':c['state'],**l,'T':c['T'],'dt':c['dt'],**ss,'initial_gauss':pde['initial_gauss'],
   'first_kick_Gauss_change':pde['first_kick_local_Gauss_change_max'],
   'initial_H':pde['rows'][0]['H'],'initial_P':pde['rows'][0]['Pz_improved'],
   'initial_P_canonical_raw':pde['rows'][0]['Pz_canonical_raw'],
   'maximum_P_change':maxabs(x['Pz_improved']-pde['rows'][0]['Pz_improved'] for x in pde['rows']),
   'max_core_boundary_characteristic_speed':float(np.exp((2 if l['spatial_gradient'] else 1)*abs(l['g'])*(l['Z']+l['h']))) }
  rec['conservative_core_reflection_time']=(l['R']-8)/rec['max_core_boundary_characteristic_speed']
  endpoints=[endpoint_diagnostics(pde[k],l['h'],l['Z']) for k in ['initial_fields','final_fields']]
  rec['endpoint_diagnostics']=endpoints
  rec['species_charge_center_velocities']=[(endpoints[1]['species_charge_centers'][j]-endpoints[0]['species_charge_centers'][j])/c['T'] if endpoints[0]['species_charge_centers'][j] is not None else None for j in [0,1]]
  rec['initial_canonical_surface_identity_residual']=pde['rows'][0]['Pz_improved']-pde['rows'][0]['Pz_canonical_raw']-endpoints[0]['surface_integral_a_z_pi_dot_n']
  rec['final_canonical_surface_identity_residual']=pde['rows'][-1]['Pz_improved']-pde['rows'][-1]['Pz_canonical_raw']-endpoints[1]['surface_integral_a_z_pi_dot_n']
  if l['boost']:
   tail=cylinder_tail(row,l['h'],l['R'],l['Z'],l['boost']);rec['initial_Coulomb_boost_tail_estimates']=tail
   gamma=1/np.sqrt(1-l['boost']**2)
   rec['initial_P_tail_completed_over_gamma_v_Erest']=(rec['initial_P']+tail[1]['P_tail'])/(gamma*l['boost']*row['E_hat'])
   rec['initial_E_tail_completed_over_gamma_Erest']=(rec['initial_H']+tail[1]['E_tail'])/(gamma*row['E_hat'])
  out['PDE'].append(rec)
 out['fall_comparisons']=[]
 groups={(r['h'],r['R'],r['Z'],r['g'],r['spatial_gradient'],r['boost']) for r in out['PDE'] if r['g'] and r['state'] in ('neutral','charged')}
 for key in sorted(groups):
  pair=[r for r in out['PDE'] if tuple(r[k] for k in ['h','R','Z','g','spatial_gradient','boost'])==key and r['state'] in ('neutral','charged')]
  if len(pair)==2:
   n=next(x for x in pair if x['state']=='neutral');c=next(x for x in pair if x['state']=='charged')
   out['fall_comparisons'].append({'h':key[0],'R':key[1],'Z':key[2],'g':key[3],'spatial_gradient':key[4],'boost':key[5],
    'neutral_a_over_minus_g':n['a_over_minus_g'],'charged_a_over_minus_g':c['a_over_minus_g'],
    'charged_minus_neutral_over_minus_g':c['a_over_minus_g']-n['a_over_minus_g']})
 out['PDE_Richardson']=[]
 for name in ['neutral','charged','high_em']:
  for R in [24.,48.]:
   rr=[x for x in out['PDE'] if x['state']==name and x['g']==.0002 and x['spatial_gradient'] and x['boost']==0 and x['R']==R]
   if len(rr)==2:
    fine=min(rr,key=lambda x:x['h']);coarse=max(rr,key=lambda x:x['h']);ratio=(coarse['h']/fine['h'])**2
    out['PDE_Richardson'].append({'state':name,'R':R,'second_order_extrapolated_a_over_minus_g':(ratio*fine['a_over_minus_g']-coarse['a_over_minus_g'])/(ratio-1),
     'fine_minus_coarse':fine['a_over_minus_g']-coarse['a_over_minus_g'],
     'qualification':'joint h,dt second-order extrapolation at fixed finite box; not an infinite-domain prediction'})
 return out

def figure(out,cfg):
 import matplotlib;matplotlib.use('Agg')
 import matplotlib.pyplot as plt
 root=Path(cfg['root']);fig,ax=plt.subplots(4,2,figsize=(13,15),constrained_layout=True)
 colors=dict(zip(SELECTION,plt.get_cmap('tab10').colors[:6]));labels={'neutral':'neutral η=1','charged':'charged η=1','high_em':'higher EM η=1','partial':'partial η=1','secondary_neutral':'neutral η=2','secondary_charged':'charged η=2'}
 xx=np.arange(6);bottom=np.zeros(6)
 for sec,col in [('chi','#4c78a8'),('Phi','#72b7b2'),('EM','#f58518')]:
  vals=[]
  for b in out['boost']:
   r=b['rest_sectors'][sec];vals.append((r['E_box']+r['E_tail']+r['stress_zz_box']+r['stress_zz_tail'])/b['E_rest'])
  ax[0,0].bar(xx,vals,bottom=bottom,label=sec,color=col);bottom+=vals
 ax[0,0].set_xticks(xx,[labels[x['state']].replace(' η=','\nη=') for x in out['boost']],fontsize=8);ax[0,0].set_ylabel('sector P / (γ v Erest)');ax[0,0].set_title('A  Boosted inertia includes all stresses');ax[0,0].legend(ncol=3,fontsize=8)
 for b in out['boost']:
  ax[0,1].plot([r['v'] for r in b['ratios']],[1e10*(r['P_over_gamma_v_Erest']-1) for r in b['ratios']],'.-',color=colors[b['state']],label=labels[b['state']])
 ax[0,1].set(xlabel='v / c',ylabel='10¹⁰ × [P / (γ v Erest) − 1]',title='B  Direct 3D quadrature + exact Coulomb tail');ax[0,1].legend(fontsize=7,ncol=2)
 uni=load(root,'uniform')['rows']
 for n in ['neutral','charged','high_em']:
  rr=[r for r in uni if r['state_id']==n and r.get('path')=='GR_like']
  ax[1,0].plot([r['U'] for r in rr],[r['E_coordinate_matter']/next(x['E_hat'] for x in out['selection'] if x['state_id']==n) for r in rr],'.-',color=colors[n],label=labels[n])
 ax[1,0].set(xlabel='U, A = exp(−U), B = exp(U)',ylabel='Ecoordinate / Eflat',title='C  Fixed-charge lapse scaling');ax[1,0].legend(fontsize=8)
 for n in SELECTION:
  rr=[r for r in out['gravity'] if r['state_id']==n]
  ax[1,1].plot([r['kappa'] for r in rr],[r['ADM_over_Eflat'] for r in rr],'.-',color=colors[n],label=labels[n])
 ax[1,1].set(xscale='log',xlabel='κgravity',ylabel='MADM / Eflat',title='D  Self-binding at unchanged conserved charges');ax[1,1].legend(fontsize=7,ncol=2)
 for n in ['neutral','charged','high_em']:
  p=load(root,'pde_'+n+'_g2_fine');t=[x['t'] for x in p['rows']];z0=p['rows'][0]['z_CoE']
  ax[2,0].plot(t,[x['z_CoE']-z0 for x in p['rows']],color=colors[n],label=labels[n])
 ax[2,0].set(xlabel='τ',ylabel='zCoE(τ) − zCoE(0)',title='E  Live free fall, g = 2 × 10⁻⁴');ax[2,0].legend(fontsize=8)
 for n in ['neutral','charged','high_em']:
  for R,ls in [(24.,'-'),(48.,'--')]:
   rr=sorted([r for r in out['PDE'] if r['state']==n and r['R']==R and r['g']==.0002 and r['boost']==0 and r['spatial_gradient']],key=lambda x:x['h'])
   if rr:ax[2,1].plot([r['h']**2 for r in rr],[r['a_over_minus_g'] for r in rr],'o'+ls,color=colors[n],label=labels[n]+f', R={R:g}')
 ax[2,1].set(xlabel='h² (dt = h / 10)',ylabel='measured a / (−g)',title='F  Grid and finite-EM-domain dependence');ax[2,1].legend(fontsize=7,ncol=2)
 for n in ['neutral','charged']:
  for R,m in [(24.,'o'),(48.,'s')]:
   rr=[r for r in out['PDE'] if r['state']==n and r['g']==0 and r['boost'] and r['h']==.15 and r['R']==R]
   ax[3,0].plot([r['boost'] for r in rr],[r['P_over_gamma_vCoE_Erest'] for r in rr],m,color=colors[n],label=labels[n]+f', R={R:g}')
 ax[3,0].set(xlabel='initial boost v / c',ylabel='finite-box P / (γ vCoE Erest)',title='G  Moving inertia: live 2D dynamics');ax[3,0].legend(fontsize=8)
 for n in ['neutral','charged','high_em']:
  p=load(root,'pde_'+n+'_g2_fine');t=np.array([x['t'] for x in p['rows']]);hh=np.array([x['H'] for x in p['rows']]);qq=np.array([x['Qp'] for x in p['rows']]);gg=np.array([x['Gauss_density_max'] for x in p['rows']])
  ax[3,1].semilogy(t,np.maximum(abs(hh/hh[0]-1),1e-17),color=colors[n],label=labels[n]+' H')
  ax[3,1].semilogy(t,np.maximum(gg,1e-17),':',color=colors[n],label=labels[n]+' Gauss')
 ax[3,1].set(xlabel='τ',ylabel='relative H drift / absolute Gauss density',title='H  Raw conservation diagnostics');ax[3,1].legend(fontsize=7,ncol=2)
 for aa in ax.ravel():aa.grid(alpha=.2)
 fig.suptitle('Path B Stage B2 • fixed parent and fixed material • author calculations, review pending',fontsize=14)
 target=Path(cfg['figure']);target.parent.mkdir(parents=True,exist_ok=True);fig.savefig(target,dpi=150);plt.close(fig)

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--input',required=True);ap.add_argument('--output',required=True);a=ap.parse_args();cfg=json.loads(Path(a.input).read_text())
 out=analyze(cfg);emit(a.output,out)
 # All numerical values are emitted before plotting or numerical validity checks.
 figure(out,cfg);out['figure']=cfg['figure'];emit(a.output,out)
 print(json.dumps({'selected_states':len(out['selection']),'PDE_runs':len(out['PDE']),'excluded_trials':out['excluded_numerical_trials']},default=encode),flush=True)
if __name__=='__main__':main()
