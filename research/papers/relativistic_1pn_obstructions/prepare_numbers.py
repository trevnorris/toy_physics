#!/usr/bin/env python3
"""Generate all evaluated manuscript numbers from pinned data, without running producers."""
import argparse,hashlib,json
from decimal import Decimal, localcontext
from fractions import Fraction
from pathlib import Path

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
 p=argparse.ArgumentParser();p.add_argument('--input',required=True);p.add_argument('--output',required=True);a=p.parse_args();root=Path(a.input).resolve();out=Path(a.output).resolve();out.mkdir(parents=True,exist_ok=True);selection=[];cache={}
 base='evidence/research/pde_ledger_v3/_measurements/'
 def add(key,file,pointer,fmt='.5g',unit='dimensionless',scale='1',scope='Saved conditional preparation; not a measurement of a microscopic medium'):
  selection.append(dict(key=key,source=base+file+'.json',pointer=pointer,format=fmt,units=unit,scale=scale,scope=scope))
 def row(key,file,index,field,**kw):add(key,file,['rows',index,*field.split('/')],**kw)
 for name,ix in [('S1',0),('S2zero',4),('S2one',6),('S2two',8),('EH',10),('linear',11)]:row('orbit-'+name,'unified_1pn_stage1_summary',ix,'ratio',fmt='.6f')
 for name,ix in [('S1',0),('EH',1),('linear',2)]:
  for field in ['ratio_primary','ratio_weak','offset_weak_over_primary','a_primary','a_weak']:
   row(name+'-'+field,'unified_1pn_stage1_strength_summary',ix,field,fmt='.6g')
 row('S2-unequal','unified_1pn_stage1_algebra',6,'ratio_eta016',fmt='.4f');row('S2-kappa','unified_1pn_stage1_algebra',6,'kappa',fmt='.1f')
 for key,i in [('impulsive',48),('adiabatic',49)]:
  row('ring-'+key,'unified_1pn_stage1_orbits',i,'ring_energy',fmt='.3e',unit='solver energy')
  row('ring-duration-'+key,'unified_1pn_stage1_orbits',i,'T_over_crossing',fmt='.3g',unit='crossing times')
 for key in ['alpha_H','beta1','beta2','p','c1']:row(key,'unified_1pn_stage1_algebra',8,key,fmt='.6g')
 for key,i in [('rho-AU-q1',17),('rho-AU-q001',18)]:row(key,'unified_1pn_stage1_algebra',i,'rho3_min_kg_m3',fmt='.4g',unit='kg/m^3',scope='Conditional saved drain-to-mass normalization, including 4pi; not a measured density')
 row('density-qtol-tight','unified_1pn_stage1_algebra',18,'tolerance_times_u2',fmt='.2g')
 add('T1-modulus-ratio','unified_1pn_stage1_quadrupole',['config','K_div_over_K'],fmt='.2g')
 add('MICROSCOPE-altitude-km','unified_1pn_stage1_bounds',['config','altitude_m'],fmt='.0f',unit='km',scale='.001')
 row('linear-index','unified_1pn_stage1_preflight',5,'numeric/linear_index_u2',fmt='.6g')
 for key in ['unmatched_alpha_em_slope_per_Phi_over_c2','coscaled_alpha_em_slope','annual_potential_interval','unmatched_annual_alpha_drift']:
  row(key,'unified_1pn_stage1_algebra',9,key,fmt='.4g')
 for key in ['mean','sigma']:row('clock-literature-'+key,'unified_1pn_stage1_algebra',9,'literature_LPI_slope/'+key,fmt='.2g')
 for key in ['orbit_energy','orbit_angular','ray_H']:row('error-'+key,'unified_1pn_stage1_summary',48,key,fmt='.4e')
 for key in ['TT_work_over_quad','TT_detector_over_quad','T1_vector_power_over_TT','T1_scalar_power_over_TT','max_energy_work_error','radius_amplitude_exponent','primary_min_fit_cycles','ordinary_quadrupole_formula']:
  row('wave-'+key,'unified_1pn_stage1_quadrupole',112,key,fmt='.6g')
 for key in ['N','L','sigma','I0','omega','ramp_time','dt','time_end']:
  add('wave-config-'+key,'unified_1pn_stage1_quadrupole',['config',key],fmt='.5g',unit='declared solver units')
 for key in ['continuum_exponent','continuum_angular_power_over_quad','saved_detector_over_continuum']:
  row('TT-'+key,'unified_1pn_stage2_derivations',13,key,fmt='.7g')
 for key in ['midpoint_k','fractional_k_shift','form_factor_power_ratio','point_extra_total']:
  row('TT-'+key,'unified_1pn_stage2_derivations',14,key,fmt='.6g')
 for j,name in [(1,'vector'),(2,'scalar')]:
  for key in ['point_channel_ratios','finite_channel_ratios']:row('T1-'+key+'-'+name,'unified_1pn_stage2_derivations',14,key+'/'+str(j),fmt='.6f')
 for i in range(3):
  row('TT-radius-'+str(i),'unified_1pn_stage2_derivations',15+i,'r',fmt='.0f',unit='solver length')
  row('TT-center-'+str(i),'unified_1pn_stage2_derivations',15+i,'fraction_of_fitted_amplitude',fmt='.2f',unit='percent of fitted amplitude',scale='100')
  row('TT-early-'+str(i),'unified_1pn_stage2_derivations',15+i,'before_center_minus_3sigma_fraction',fmt='.2f',unit='percent of fitted amplitude',scale='100')
 for field in ['MICROSCOPE_eta_abs_budget','Cassini_gamma_abs_budget','EM_composition_difference']:row(field,'unified_1pn_stage1_bounds',0,field,fmt='.5g')
 for key in ['MICROSCOPE_mean','Cassini_mean','Cassini_sigma','z_confidence','w_over_c','binary_ratio','binary_sigma','altitude_m']:
  add('obs-'+key,'unified_1pn_stage1_bounds',['config',key],fmt='.5g')
 for i in range(2):add('obs-MICROSCOPE-sigma'+str(i),'unified_1pn_stage1_bounds',['config','MICROSCOPE_sigma',i],fmt='.2g')
 curves=json.loads((root/(base+'unified_1pn_stage1_bounds.json')).read_text())['rows'][2]
 for name,field in [('T3a-bound','T3a_MICROSCOPE_f_upper'),('Cassini-bound','T3a_T3b_Cassini_template_f_upper')]:
  add(name,'unified_1pn_stage1_bounds',['rows',2,field,len(curves[field])-1],fmt='.5g',scope='Largest saved range; declared single-observable envelope, no joint fit')
 for key in ['published_alpha1_lambda_m','vector_plot_alpha1_lambda_m']:
  row('EotWash-'+key,'unified_1pn_stage1_bounds',3,key,fmt='.3g' if key=='published_alpha1_lambda_m' else '.4f',unit='micrometre',scale='1000000')
 for i,name in [(9,'B1913'),(66,'J1738')]:
  for key in ['monopole_over_GR_per_f_bmon2','dipole_over_GR_per_f_delta_charge2','scalar_quadrupole_over_GR_per_f','six_scalar_quadrupole_over_PM','GR_direct_over_PM']:
   row(name+'-'+key,'unified_1pn_stage2_corridor2_pf_and_binary',i,key,fmt='.7g')
  for key in ['e','m1_Msun','m2_Msun','period_days']:row(name+'-'+key,'unified_1pn_stage2_corridor2_pf_and_binary',i,'inputs/'+key,fmt='.8g')
 for i,name in enumerate(['B1913','J1738']):
  for key in ['positive_power_budget','f_delta_charge_squared_upper','f_Delta_s_squared_upper_T3b']:row(name+'-'+key,'unified_1pn_stage2_summary',i,key,fmt='.6g')
 for i,name in [(1,'generic'),(2,'cancellation')]:
  for key in ['alpha1','alpha2','GW_speed_minus_metric']:row('aether-'+name+'-'+key,'unified_1pn_stage2_corridor2_pf_and_binary',i,key,fmt='.7g')
 for key in ['fixed_tensor_optical_thickness_fraction_for_1e15','unlocked_tensor_bare_over_loaded_minus1','bare_speed','loaded_speed']:
  row('lock-'+key,'unified_1pn_stage2_corridor2_pf_and_binary',8,key,fmt='.7g')
 for key in ['N_harm','quadrature_nodes']:add('binary-'+key,'unified_1pn_stage2_corridor2_pf_and_binary',['config',key],fmt='.0f')
 for key in json.loads((root/'OBSERVATIONAL_INPUTS.json').read_text())['values']:
  selection.append(dict(key=key,source='OBSERVATIONAL_INPUTS.json',pointer=['values',key],format='.0e' if key.startswith('unplotted-') and key!='unplotted-T3a-min-mm' else '.6g',units='see primary-source record',scale='1',scope='Explicit literature input or labeled comparator; see source record'))
 # Evaluated algebraic values point to the current paired record, never an observation alias.
 comparison=json.loads((root/'calculations/results/verification_summary.json').read_text())
 aliases={'FP-heavy':'fp.pole_low1','FP-tachyon':'fp.pole_high0','c13-chosen-lower':'display.c13_chosen_lower','c13-upper':'display.c13_upper','c13-published-lower':'display.c13_published_lower','J1738-symmetric-envelope':'display.J1738_symmetric','J1738-loss-envelope':'display.J1738_loss','S2-alpha1-fit':'s2.ppn_alpha1_fitted','slab-soft-scale':'display.slab_soft_scale','slab-Cassini-beta':'display.slab_Cassini_beta_upper','J1738-sensitivity-example':'display.J1738_sensitivity_example','rho-ratio-q1':'display.density_critical_ratio_q1','rho-ratio-q001':'display.density_critical_ratio_q001','Shapiro-flat-difference':'display.shapiro_difference','Shapiro-flat-magnitude':'display.shapiro_magnitude'}
 for key,record_id in aliases.items():
  index=next(i for i,r in enumerate(comparison['checks']) if r['id']==record_id)
  selection.append(dict(key=key,source='calculations/results/verification_summary.json',pointer=['checks',index,'sympy'],record_id=record_id,format='.1g' if key in {'rho-ratio-q1','rho-ratio-q001'} else '.6g',units='dimensionless',scale='1',scope='Computed paired algebra; exact action pole or declared single-observable envelope/linear speed conversion'))
 for key,index in [('FP-low',0),('FP-high',2)]:
  selection.append(dict(key=key,source='calculations/verification_config.json',pointer=['fp_mass_squared_pairs',index,1],format='.2g',units='declared natural tensor units',scale='1',scope='Ablation preparation, not observational input'))
 row('J1738-budget','unified_1pn_stage2_summary',1,'positive_power_budget',fmt='.2g',scope='Frozen rounded illustrative symmetric envelope; not a likelihood')
 records={};tex=[r'% Generated from immutable source selectors by prepare_numbers.py.',r'\newcommand{\val}[1]{\csname number-#1\endcsname}']
 def formatted(value,fmt):
  general=fmt.endswith('g')
  if value and abs(value)<Decimal('0.001'):
   # Preserve the requested significant digits while making small values legible.
   digits=int(fmt[1:-1]) if fmt.startswith('.') and fmt[-1] in 'gef' else 6
   fmt='.'+str(max(0,digits-1))+'e'
  value=format(value,fmt)
  if 'e' in value.lower():
   mant,exponent=value.lower().split('e')
   if general and '.' in mant:mant=mant.rstrip('0').rstrip('.')
   return mant+r'\times10^{'+str(int(exponent))+'}'
  return value
 for entry in selection:
  path=root/entry['source'];cache.setdefault(entry['source'],json.loads(path.read_text(),parse_float=Decimal,parse_int=Decimal));value=cache[entry['source']]
  for part in entry['pointer']:value=value[int(part)] if isinstance(value,list) else value[part]
  if value is None:display=r'\text{not applicable}'
  else:
   rational=Fraction(str(value).replace(' ',''))
   display=formatted((Decimal(rational.numerator)/Decimal(rational.denominator))*Decimal(entry['scale']),entry['format'])
  records[entry['key']]={**entry,'source_sha256':sha(path),'full_literal':str(value),'display_tex':display}
  tex.append(r'\expandafter\def\csname number-'+entry['key']+r'\endcsname{'+display+'}')
 # Local data reduction: unweighted least-squares log-log slope at the three saved radii.
 # Reconstruct fitted plus amplitude from its saved center-window peak and fraction;
 # multiply by the earlier-window fraction. Normalize logs to the first point, avoiding
 # logarithms of dimensional quantities. This is a finite-radius diagnostic, not a new PDE run.
 precursor_source=base+'unified_1pn_stage2_derivations.json';precursor_path=root/precursor_source
 raw=json.loads(precursor_path.read_text(),parse_float=Decimal,parse_int=Decimal)
 indices=[15,16,17];fields=['r','max_abs_before_center_arrival','fraction_of_fitted_amplitude','before_center_minus_3sigma_fraction']
 operands=[{field:str(raw['rows'][i][field]) for field in fields} for i in indices]
 with localcontext() as ctx:
  ctx.prec=50
  radii=[Decimal(r['r']) for r in operands]
  fitted=[Decimal(r['max_abs_before_center_arrival'])/Decimal(r['fraction_of_fitted_amplitude']) for r in operands]
  fractions=[Decimal(r['before_center_minus_3sigma_fraction']) for r in operands]
  absolute=[amp*frac for amp,frac in zip(fitted,fractions)]
  x=[(r/radii[0]).ln() for r in radii];xmean=sum(x)/Decimal(len(x))
  def slope(values):
   y=[(value/values[0]).ln() for value in values];ymean=sum(y)/Decimal(len(y))
   return sum((xx-xmean)*(yy-ymean) for xx,yy in zip(x,y))/sum((xx-xmean)**2 for xx in x)
  slopes={'fractional':str(slope(fractions)),'fitted_amplitude':str(slope(fitted)),'absolute':str(slope(absolute))}
 key='TT-absolute-precursor-exponent';value=slopes['absolute'];display=formatted(Decimal(value),'.3g')
 entry=dict(key=key,source=precursor_source,pointers=[['rows',i,field] for i in indices for field in fields],format='.3g',units='dimensionless log-log slope',scale='1',scope='Three-radius plus-polarization peak before t=r-3 sigma; unweighted log-log fit, no asymptotic or uncertainty claim',operation='Afit_i=center_peak_i/center_fraction_i; E_i=Afit_i*early_fraction_i; x_i=ln(r_i/r_0); y_i=ln(E_i/E_0); slope=sum((x-xmean)*(y-ymean))/sum((x-xmean)^2)',precision_decimal_digits=50)
 selection.append(entry);records[key]={**entry,'source_sha256':sha(precursor_path),'operands':operands,'fitted_plus_amplitudes':[str(x) for x in fitted],'absolute_early_plus_peaks':[str(x) for x in absolute],'component_slopes':slopes,'full_literal':value,'display_tex':display}
 tex.append(r'\expandafter\def\csname number-'+key+r'\endcsname{'+display+'}')
 # Counts are package metadata, not physical observations.
 comparison=json.loads((root/'calculations/results/verification_summary.json').read_text())
 counts=comparison['counts'];metadata=[('paired-'+key.replace('_','-'),value) for key,value in counts['by_class'].items()]+[('paired-layer-'+key,value) for key,value in counts['by_layer'].items()]+[('paired-derived-and-numerical',counts['derived_and_numerical'])]
 for key,val in metadata+[('paired-count',comparison['counts']['compared']),('paired-agree',comparison['counts']['agree']),('source-files',len(json.loads((root/'SOURCE_MANIFEST.json').read_text())['files']))]:
  records[key]={'source':'calculations/results/verification_summary.json' if key!='source-files' else 'SOURCE_MANIFEST.json','full_literal':str(val),'display_tex':str(val),'units':'metadata count','scope':'Serialization/coverage count, not independent proofs'}
  tex.append(r'\expandafter\def\csname number-'+key+r'\endcsname{'+str(val)+'}')
 spec=json.loads((root/'calculations/dimension_spec.json').read_text())
 for key,val in [('dimension-positive',sum(r['equation']!='negative_control' for r in spec['checks'])),('dimension-invalid',sum(r['equation']=='negative_control' for r in spec['checks'])),('dimension-inherited',sum('expression' in r for r in spec['inherited'])),('dimension-symbols',len(spec['symbols']))]:
  records[key]={'source':'calculations/dimension_spec.json','source_sha256':sha(root/'calculations/dimension_spec.json'),'full_literal':str(val),'display_tex':str(val),'units':'metadata count','scope':'Dimensional coverage count, not independent physical proofs'}
  tex.append(r'\expandafter\def\csname number-'+key+r'\endcsname{'+str(val)+'}')
 (out/'number_selection.json').write_text(json.dumps(selection,indent=2)+'\n');(out/'NUMBER_PROVENANCE.json').write_text(json.dumps({'baseline':'e3c81cde406460a86b25678e42a64454a8d12e36','numbers':records,'formatting':'Decimal rounding of original literals; scale changes explicitly declared. Exact integers in equations are algebra, not empirical numbers.'},indent=2)+'\n');(out/'numbers.tex').write_text('\n'.join(tex)+'\n');print(json.dumps({'macros':len(records)}))
if __name__=='__main__':main()
