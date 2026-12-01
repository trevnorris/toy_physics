#!/usr/bin/env python3
"""Author-maintained declarative registry builder; reads JSON structure only."""
import argparse,json
from pathlib import Path
p=argparse.ArgumentParser();p.add_argument('--input',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();root=a.input;out=[]
M='evidence/research/pde_ledger_v3/_measurements/'
def add(key,name,match,field,units='dimensionless',stat='saved scalar',fmt='.6g',array='rows',kind='measured',lim='Conditional standalone preparation; see CLAIM_EVIDENCE.md'):
 path=M+name+'.json';d=json.loads((root/path).read_text());rows=d[array];hits=[i for i,r in enumerate(rows) if all(r.get(k)==v for k,v in match.items())]
 if len(hits)!=1:raise ValueError((key,hits))
 pointer='/'+array+'/'+str(hits[0])+'/'+field
 out.append(dict(id=key,source=path,selector=pointer,units=units,preparation=match,statistic_window=stat,kind=kind,format=fmt,limitation=lim))
S1='charge_light_stage1_discriminators';S2='charge_light_stage2_summary_closeout';SH='charge_light_stage2_sharp_summary'
for key,prot in [('open','A_open_transfer'),('loop','B_closed_loop_refined'),('mismatch','C_mismatch_01_refined')]:
 for fld,suffix in [('post_E_zero','zero'),('post_E_transverse','wave')]:add(key+suffix,S1,{'protocol':prot},fld,'Stage 1 lattice energy','trapezoidal time mean over saved post-drive samples T <= t <= 2T',array='lattice_summaries')
add('exponent',S1,{'test':'mismatch_scaling'},'fitted_log_slope',stat='saved log fit of Ezero/Etransverse at mismatch .001,.01,.03',array='comparisons',kind='fitted')
add('workone',S1,{'protocol':'A_open_transfer'},'max_energy_work_error','Stage 1 lattice energy','maximum sampled absolute error',array='lattice_summaries')
for key,prot in [('sym','M1_symmetric'),('asym','M2_single_spring')]:
 for field,suffix in [('post_E_zero','zero'),('post_E_gapped','gap'),('max_energy_work_error','work'),('max_Gauss','gauss')]:add(key+suffix,S2,{'test':'lattice_summary','name':'monopole','protocol':prot},field,'lattice energy' if suffix!='gauss' else 'lattice electric flux per cell','trapezoidal time mean on T <= t <= 2T for energies; max over reported diagnostics for residuals')
for field,suffix in [('initial_over_open_dressed','initial'),('pre_frozen_ratio_mean','pre'),('pre_apparent_mass_over_4thirds_mean','mass')]:
 for i in range(2):add(suffix+str(i+1),S2,{'test':'em_summary','name':'em_e1'},field+'/'+str(i),stat='t=0 for initial; arithmetic mean on 8 <= t <= 14 for pre/mass')
for case in ['em_e1','em_e2','em_e3_parallel','em_e3_antiparallel','em_e3_turnon','em_e4_grid','em_e4_dt']:
 for fld in ['max_absolute_energy_error','max_relative_energy_error','max_momentum_norm_error','max_relative_Gauss','max_magnetic_Gauss','max_longitudinal_W_kinetic']:
  add(case+'-'+fld,S2,{'test':'em_summary','name':case},fld, {'max_absolute_energy_error':'EM energy','max_relative_energy_error':'dimensionless','max_momentum_norm_error':'EM momentum','max_relative_Gauss':'dimensionless','max_magnetic_Gauss':'EM magnetic-field / length (L2 discrete norm)','max_longitudinal_W_kinetic':'EM energy'}[fld],'maximum over saved samples 0 <= t <= 30')
for nm in ['em_e4_grid','em_e4_dt']:add(nm+'diff',S2,{'test':'em_refinement','name':nm},'max_acceleration_difference_over_primary_peak',stat='max over common samples / primary peak')
add('magratio',S2,{'test':'magnetic_comparison','t':0},'difference_ratio/0',stat='initial partner magnetic difference / finite-box Darwin difference')
for t in [20,30]:add('turnon'+str(t),S2,{'test':'magnetic_comparison','t':t},'turnon_over_instantaneous_Darwin/0',stat='sample at t='+str(t))
for case,body,key in [('E1',1,'lwone'),('E1',2,'lwtwo'),('E2',1,'lwrep')]:
 for fld,suf in [('LW_factor_mean','factor'),('instantaneous_mean','inst'),('LW_rescaled_box_mean','raw'),('LW_gamma3_mean','mass'),('LW_frozen_images_mean','image')]:
  add(key+suf,S2,{'test':'LW_window','name':case,'body':body},fld,stat='arithmetic mean over saved t=24,...,30',array='closeout_LW_rows',lim='Point-charge LW factor on periodic static comparator omits uniform torus E; not exact closure')
for nm,key in [('sharp_thin','thin'),('sharp_thick','thick'),('sharp_thin_refine','fine')]:
 for fld,suf,fmt in [('half_input_delay','delay','.1f'),('mean_delay','mean','.1f'),('continuum_delay','theory','.1f'),('half_input_ratio','ratio','.6f')]:
  add(key+suf,SH,{'test':'sharp_delay','name':nm},fld,'substrate-time box units' if suf!='ratio' else 'dimensionless','detector cumulative half-input time minus matching uniform control; mean separately',fmt,kind='analytic benchmark' if suf=='theory' else 'measured')
for nm,key in [('sharp_uniform','uniform'),('sharp_thin','thin'),('sharp_thick','thick'),('sharp_uniform_refine','ufine'),('sharp_thin_refine','fine')]:
 for fld in ['max_relative_energy_error','max_strip_flux_closure','max_far_flux_closure','max_boundary_energy_fraction','transmitted','reflected','energy_middle','net_far_flux_over_E0','max_checkerboard_kinetic_over_E0','centroid_fit_speed','discrete_group_speed','analytic_group_speed','bulk_energy_initial']:
  add(key+'-'+fld,SH,{'test':'sharp_run','name':nm},fld,'guide speed' if 'speed' in fld else 'dimensionless','saved run statistic; final fractions or sampled maxima; t_end=515997.9293866092',fmt='.16f' if fld=='transmitted' else '.6g',kind='fitted' if fld=='centroid_fit_speed' else 'analytic benchmark' if fld=='analytic_group_speed' else 'measured')
for fld,key in [('c_ph','cphase'),('c_g','cgroup'),('alpha_H','alpha'),('bulk_energy_fraction','bulkfrac')]:
 add(key,'charge_light_stage1_bulk',{'test':'guided','ratio':.0001},fld,'guide speed' if fld.startswith('c_') else 'dimensionless','fixed omega/omega0=1e-4, H=80',fmt='.9f',kind='computed continuum benchmark')
for fld,key in [('alpha_phase','alphaphase'),('alpha_group','alphagroup')]:add(key,S2,{'test':'guided_summary','name':'guided_uniform'},fld,stat='continuum fixed-frequency derivative at omega/omega0=.05',fmt='.9f',kind='computed continuum benchmark')
for nm,key in [('guided_thin','oldthin'),('guided_thin_refine','oldfine')]:add(key,S2,{'test':'guided_comparison','name':nm},'half_input_flux_delay','substrate-time box units','old Cartesian half-input detector delay relative matching uniform',fmt='.1f')
add('guidewindow',SH,{'test':'sharp_run','name':'sharp_uniform'},'time_end','guide substrate time','final observation time',fmt='.16f',kind='imposed window as executed')
for key in ['primary_absolute_error','refined_absolute_error']:
 add('sharp-'+key,SH,{'test':'refinement_comparison'},key,'guide substrate time','absolute half-input delay minus fixed continuum comparison',fmt='.16g')
# Pass 2 saved-data diagnostics and explicitly declared display transforms.
for case,body in [('E1',1),('E1',2),('E2',1)]:
 path='calculations/b1_results.json';d=json.loads((root/path).read_text());rows=d['rows'];i=next(i for i,r in enumerate(rows) if r.get('test')=='window' and r['case']==case and r['body']==body and r['window_name']=='late')
 for suffix,field,fmt,unit in [('box','restored_box_mean','.6f','dimensionless'),('image','restored_source_frozen_images_mean','.6f','dimensionless'),('self','restored_source_images_plus_analytic_self_mean','.6f','dimensionless'),('oppmin','opposition_percent_live_min','.2f','percent'),('oppmax','opposition_percent_live_max','.2f','percent')]:
  key='b1-'+case.lower()+'-'+str(body)+'-'+suffix
  if case=='E2' and suffix=='image':
   add(key,S2,{'test':'LW_window','name':'E2','body':1},'LW_frozen_images_mean',stat='arithmetic mean t=24,...,30; uniform E exactly zero, so restoration is unchanged',fmt=fmt,array='closeout_LW_rows',lim='Point-charge factor and static source-frozen images; not exact periodic fields')
  else:out.append(dict(id=key,source=path,selector='/rows/'+str(i)+'/'+field,units=unit,preparation={'case':case,'body':body},statistic_window='unweighted mean or min/max over saved integer times 24 through 30',kind='saved-data reduction' if suffix!='self' else 'analytic unretarded estimate on saved positions',format=fmt,limitation='Uniform field restored to approximate comparator; no periodic retarded self-force closure; see calculations/README.md'))
for body,stat in [(1,'min'),(2,'max')]:
 path='calculations/b1_results.json';rows=json.loads((root/path).read_text())['rows'];i=next(i for i,r in enumerate(rows) if r.get('test')=='window' and r['case']=='E1' and r['body']==body and r['window_name']=='pre')
 out.append(dict(id='b1-pre-'+stat,source=path,selector='/rows/'+str(i)+'/opposition_percent_live_'+stat,units='percent',preparation={'case':'E1','body':body},statistic_window='minimum (body 1) or maximum (body 2) over saved t=8,...,14; combined body range',kind='saved-data reduction',format='.2f',limitation='Relative to measured acceleration times open dressed mass'))
add('damping-bound',S1,{'test':'optical_loss_bound'},'linearized_D_over_Iomega0_for_0p1percent_loss',stat='weak-loss tangent at frequency ratio 1e-4, 0.1 percent per wavelength',fmt='.2e',array='comparisons',kind='linearized analytic benchmark',lim='Not an exact finite-loss root')
for key,fam,field,fmt in [('drain-universal','neutral','D_over_M_min','.3f'),('drain-area-min','area_collar','D_over_M_min','.2f'),('drain-area-max','area_collar','D_over_M_max','.2f'),('drain-area-spread','area_collar','fractional_spread_over_min','.1f')]:
 add(key,S1,{'test':'family_comparisons'},'families/'+fam+'/'+field,'native drain/mass units' if key!='drain-area-spread' else 'percent',stat='saved isolated-family extrema; fractional spread relative to minimum',fmt=fmt,array='comparisons')
 if key=='drain-area-spread':out[-1]['transform']='percent'
for key,field,fmt in [('negative-hierarchy','force_ratio','.3f'),('hierarchy-bound','proposed_bound','.1f')]:add(key,'charge_light_stage1_em',{'test':'isolated','family':'negative_collar','B_neut':0},field,stat='radially stable first negative-collar control',fmt=fmt,kind='measured reduced-family result' if key=='negative-hierarchy' else 'proposed analytic bound with omitted positivity assumption')
for nm,key in [('sharp_thin','thin'),('sharp_thin_refine','fine')]:
 add(key+'-transmission-defect',SH,{'test':'sharp_run','name':nm},'transmitted',stat='one minus final net detector transmission at the fixed finite window',fmt='.2e');out[-1]['transform']='one_minus'
for row in out:
 if '-max_' in row['id'] or row['id'].endswith('-net_far_flux_over_E0'):row['format']='.4g'
 if row['id']=='guidewindow':row['format']='.4g'
# Every imposed scalar in run configs is retained literally, including integration and observation parameters.
for f in sorted((root/'evidence/software/stage1_solver/tools').glob('charge_light_stage*_config.json')):
 d=json.loads(f.read_text())
 def walk(v,ptr):
  if isinstance(v,dict):
   for k,x in v.items():walk(x,ptr+'/'+k)
  elif isinstance(v,list):
   for i,x in enumerate(v):walk(x,ptr+'/'+str(i))
  elif isinstance(v,(int,float)) and not isinstance(v,bool):
   top=ptr.split('/')[1]
   units={'N':'grid count','Nx':'grid count','Nw':'grid count','side':'grid count','L':'EM length','positions':'EM length','sigmas':'EM length','charges':'EM charge','body_masses':'EM mass','velocities':'EM length / substrate time','epsilon':'EM Q^2 T^2 / (M L^3)','mu':'EM M L / Q^2','c_s':'box length / substrate time','c_w':'box length / substrate time','c':'box length / substrate time','time_end':'box substrate time','dt':'box substrate time','H0':'guide length','w_max':'guide length','flux_w':'guide length','C':'4D angular modulus M / (T^2 Theta^2)','rho':'4D angular inertia density M / (L^2 Theta^2)','I_b':'4D reference inertia M / Theta^2','omega_ratio':'dimensionless','thin_fraction':'dimensionless','width_wavelengths':'dimensionless wavelength count','domain_widths':'dimensionless width count','start_widths':'dimensionless width count','end_widths':'dimensionless width count','packet_wavelengths':'dimensionless wavelength count'}.get(top,'declared native-box parameter; see frozen configuration and dimensional registry')
   out.append(dict(id='config-'+f.stem+ptr.replace('/','-'),source=str(f.relative_to(root)),selector=ptr,units=units,preparation=f.stem,statistic_window='imposed configuration value',kind='imposed',format='.17g',limitation='Not a measured prediction'))
 walk(d,'')
# Post-baseline controls are separately inventoried, never merged into frozen evidence.
from supplement_selections import build as supplement_numbers
supplement,unavailable=supplement_numbers(root)
out.extend(supplement)
from pass5_provenance import numbers as pass5_numbers
out.extend(pass5_numbers(root))
from pass6_provenance import numbers as pass6_numbers
out.extend(pass6_numbers(root))
# Uniform scientific notation for small displayed non-configuration decimals.
from decimal import Decimal
_literal_cache={}
for row in out:
 if row['id'].startswith('config-') or row.get('transform')=='percent':continue
 path=row['source']
 if path not in _literal_cache:_literal_cache[path]=json.loads((root/path).read_text(),parse_float=str,parse_int=str)
 value=_literal_cache[path]
 for key in row['selector'].strip('/').split('/'):
  key=key.replace('~1','/').replace('~0','~');value=value[int(key)] if isinstance(value,list) else value[key]
 value=Decimal(str(value))
 if row.get('transform')=='one_minus':value=1-value
 if 0<abs(value)<Decimal('0.001') and row['format'][-1] in 'fg':row['format']='.3e'
if len({r['id'] for r in out})!=len(out):raise ValueError('Duplicate number identifiers')
conventions={'exact_mathematical_constants':'Integers, rational coefficients, mode multiplicities and algebraic zeros in equations are exact structural quantities; source equations and selectors are mapped in CLAIM_EVIDENCE.md.',
'report_precision':'N1 metric controls retain only report precision. B1 restored ratios are now an author-written saved-data reduction, not independent review; E2 image mean is selected directly from the frozen summary because uniform_E is exactly zero.',
'unit_basis':['M','L','T','Q','Theta'],'counts':'Frozen audit inventory: 101 dimension_check rows, 98 compatible and 3 intentional negative controls; seven original EM runs and five original sharp runs. Post-baseline controls are enumerated separately in OPTION_B_MANIFEST.json.', 'supplement':'Author-written post-baseline controls, not yet independently reviewed; SOURCE_MANIFEST.json and evidence bytes remain unchanged.', 'supplement_unavailable_quantities':unavailable}
a.output.write_text(json.dumps(dict(baseline_commit='3b9e18415017f3dcdee0f21771ab17ce8290fef8',numbers=out,conventions=conventions),indent=2)+'\n')
print('Declared selections',len(out))
