"""Assess the completed stable Fourier refinement and reconcile its origin term."""
import json,argparse
from pathlib import Path
import mpmath as mp
p=argparse.ArgumentParser();p.add_argument('--stable',type=Path,required=True);p.add_argument('--prior',type=Path,required=True);p.add_argument('--origin',type=Path,required=True);p.add_argument('--audit',type=Path,required=True);p.add_argument('--output',type=Path,required=True);args=p.parse_args();mp.mp.dps=100;ref=json.loads(args.stable.read_text());prior=json.loads(args.prior.read_text());origin=json.loads(args.origin.read_text());audit=json.loads(args.audit.read_text());out={}
def txt(x):return mp.nstr(x,85)
def emit(k,v):out[k]=v;args.output.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
errors={};locations={}
for key,row in ref.items():
 if key.endswith('_comparisons'):
  emit(key,row)
  for label,values in row.items():
   for i,pair in enumerate(values):
    for ch,value in enumerate(pair):
     e=abs(mp.mpf(value));errors.setdefault(label,[]).append(e)
     if label not in locations or e>locations[label][0]:locations[label]=(e,key,ref['scope']['populations'][i],['Phi','Psi'][ch])
emit('controls',{'maxima':{k:txt(max(v)) for k,v in errors.items()},'locations':{k:{'row':v[1],'population':v[2],'potential':v[3]} for k,v in locations.items()},'qualification':'Observed independent-order and spectral-mesh differences, not rigorous total-error bounds.'})
comparisons=[]
for key,row in audit.items():
 if 'differences' in row:comparisons+=list(map(lambda x:abs(mp.mpf(x)),row['differences']))
emit('stable_kernel_crosscheck',{'component_values':len(comparisons),'max_100_digit_reference_difference':txt(max(comparisons)),'source':str(args.audit),'scope':'Selected existing nodes independently evaluated at 100 digits; no uniform interpolation-error claim.'})
for mesh in [32768,65536]:
 for name in ref['scope']['populations']:
  Aold=mp.mpf(prior[f'mesh{mesh}_Einstein']['A'][name]);Anew=mp.mpf(ref[f'mesh{mesh}_Einstein']['A'][name]);ratio=Aold/Anew;eta=max(mp.mpf(origin[f'mesh{mesh}_{name}_ch{ch}_operands']['inverse_denominator_fraction_upper']) for ch in [0,1])*abs(ratio);multiplier=max(abs(ratio),ratio**2/(1-eta));emit(f'mesh{mesh}_{name}_origin_rescaling',{'Aold':txt(Aold),'Anew':txt(Anew),'correction_ratio':txt(ratio),'new_eta_upper':txt(eta),'component_error_bound_multiplier':txt(multiplier),'proof':'The analytic correction is proportional to 1/A. Its positive remainder terms scale as 1/|A| or 1/(A²(1-eta)); the saved multiplier conservatively covers both.'})
  if eta>=1:raise ArithmeticError('Origin denominator bound unresolved for refined A.')
  for ir in range(17):
   old=origin[f'mesh{mesh}_{name}_r{ir}'];raw=list(map(mp.mpf,ref[f'mesh{mesh}_r{ir}_d24_g24_N32_M96']['Phi_Psi_over_minus_GM_by_r'][name]));correction=[mp.mpf(x)*ratio for x in old['Phi_Psi_origin_correction']];bounds=[mp.mpf(x)*multiplier for x in old['origin_component_error_upper']];emit(f'mesh{mesh}_{name}_r{ir}',{'r_kappa':old['r_kappa'],'uncorrected_stable_potential':list(map(txt,raw)),'origin_correction':list(map(txt,correction)),'origin_component_error_upper':list(map(txt,bounds)),'Phi_Psi_over_minus_GM_by_r':list(map(txt,[x+y for x,y in zip(raw,correction)]))})
emit('coverage',{'epsilon':ref['scope']['epsilon'],'base_mass_over_kappa':ref['scope'].get('base_mass_over_kappa','0'),'populations':len(ref['scope']['populations']),'radii':17,'spectral_meshes':2,'original_low_momentum_samples_reused':True,'precision_limited_high_momentum_samples_superseded':True,'all_R3_static_preparations_complete':False,'global_pole_census':False})
