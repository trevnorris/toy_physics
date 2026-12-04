#!/usr/bin/env python3
"""Select and format saved numbers; every numeric macro retains its JSON pointer."""
from common import *
from decimal import Decimal
def main():
 root,out=cli();guarded();out.mkdir(parents=True,exist_ok=True);numbers={};cache={}
 b1=MEAS+'path_b_stage1_b1_data/package_summary.json.gz';b2=MEAS+'path_b_stage2_b2_data/analysis.json.gz';b3=MEAS+'path_b_stage3_b3_data/raw/analysis_completion.json.gz';work=MEAS+'path_b_stage3_b3_data/raw/work_diagnostics.json.gz';forces=MEAS+'path_b_stage3_b3_data/raw/field_forces.json.gz'
 def data(path):
  if path not in cache:cache[path]=read(root/path)
  return cache[path]
 def add(key,path,ptr,fmt='.6g',scale='1',qualification='',operation=None):
  value=pointer(data(path),ptr)
  if operation and operation['kind']=='count_matching':value=sum(all(row[k]==v for k,v in operation['where'].items()) for row in value)
  if operation and operation['kind']=='max_abs_sources':value=max(abs(Decimal(str(pointer(data(r['source']),r['pointer'])))) for r in operation['operands'])
  if operation and operation['kind']=='relative_percent':
   ref=pointer(data(operation['reference_source']),operation['reference_pointer']);operation['reference_sha256']=sha(root/operation['reference_source']);value=(Decimal(str(value))/Decimal(str(ref))-1)*100
  literal=str(value);v=format(Decimal(literal)*Decimal(scale),fmt)
  if 'e' in v.lower():mant,ex=v.lower().split('e');v=mant+r'\times10^{'+str(int(ex))+'}'
  numbers[key]={'source':path,'source_sha256':sha(root/path),'pointer':ptr,'full_literal':literal,'format':fmt,'scale':scale,'display_tex':v,'qualification':qualification}
  if operation:numbers[key]['operation']=operation
 for i,row in enumerate(data(b2)['selection']):
  name=row['state_id'].replace('_','-')
  for field,fmt,scale in [('Q_hat','.4f','1'),('E_hat','.4f','1'),('E_over_Q_hat','.6f','1'),('R_wall','.4f','1'),('f_EM','.3f','100')]:add(name+'-'+field.replace('_','-'),b2,f'/selection/{i}/{field}',fmt,scale)
 add('primary-fold-fEM',b1,'/turns/primary_frequency_minimum/state/f_EM','.2f','100')
 rep_virials=[]
 for row in data(b2)['selection']:
  source=MEAS+row['source']['path'].split('_measurements/',1)[1];ptr=f"/rows/{row['source']['row']}/virial_relative"
  rep_virials.append({'state':row['state_id'],'source':source,'source_sha256':sha(root/source),'pointer':ptr,'full_literal':str(pointer(data(source),ptr))})
 winner=max(rep_virials,key=lambda r:abs(Decimal(r['full_literal'])))
 add('representative-virial-max',winner['source'],winner['pointer'],'.3g',qualification='Maximum absolute saved virial_relative across the six selected representative states; all operands retained.',operation={'kind':'max_abs_sources','selection_source':b2,'selection_pointer':'/selection','selection_sha256':sha(root/b2),'operands':rep_virials})
 for i in range(3):add('box-R-'+str(i),b1,f'/boxes/{i}/R','.0f')
 i=max(range(len(data(b2)['gravity_limits'])),key=lambda i:data(b2)['gravity_limits'][i]['max_Komar_ratio_error']);add('Komar-max',b2,f'/gravity_limits/{i}/max_Komar_ratio_error','.2g')
 uniform=MEAS+'path_b_stage2_b2_data/uniform.json.gz';add('uniform-probe-count',uniform,'/rows','.0f',qualification='Counts the fixed-charge probes; excludes fixed-frequency ablations.',operation={'kind':'count_matching','where':{'fixed_frequency_ablation':False}})
 geo=MEAS+'path_b_stage3_b3_data/raw/geodesics_charged.json.gz'
 for val in [2,12]:
  i=next(i for i,x in enumerate(data(geo)['rows'][0]['null']) if x['impact_over_wall']==val);add('grazing-'+str(val),geo,f'/rows/0/null/{i}/impact_over_wall','.0f')
 for Rbox in [24,48,96]:
  i=next(i for i,x in enumerate(data(b2)['round3']['slopes']) if x['target']=='charged_minus_neutral' and x['metric']=='gr' and x['bc']=='curved_exact' and x['R']==Rbox and x['h']==.3)
  j=data(b2)['round3']['slopes'][i]['g'].index(.0001);add('fall-finite-'+str(Rbox),b2,f'/round3/slopes/{i}/y/{j}','.0f','1000000',qualification='Finite-box lever arm at h=0.3, g=1e-4, curved initial Gauss data.')
 for k in ['first_law_ratio_min','first_law_ratio_max','max_abs_relative_virial']:add('b1-'+k.replace('_','-'),b1,'/extrema/'+k,('.12g' if 'first_law' in k else '.6g'),qualification='All archived branch samples, not the narrower independently reproduced subset.')
 for state in ['charged','high_em','neutral']:
  target=state+'_minus_neutral' if state!='neutral' else state
  for route in ['direct','analytic']:
   prefix=f'/round3/summaries/{target}/curved_exact/{route}'
   add('fall-'+state.replace('_','-')+'-'+route,b2,prefix+'/primary/intercept','.6g')
   for j,label in enumerate(['low','high']):add('fall-'+state.replace('_','-')+'-'+route+'-'+label,b2,prefix+f'/expanded_sensitivity_range/{j}', '.6g',qualification='Deterministic model/window/box/grid sensitivity envelope, not a statistical confidence interval.')
 for i,row in enumerate(data(b3)['two_body_Coulomb']):
  if row['state']=='charged' and row['separation']==28 and row['lattice']['h']==.2 and row['lattice']['R']==36:
   name='like' if row['charge_sign']==1 else 'opposite'
   for j,f in enumerate(row['fits']):
    if f['window']==[0.,8.] and f['centroid'] in ['charge_center','total_partition_CoE']:add('coulomb-'+name+'-'+('charge' if f['centroid']=='charge_center' else 'total'),b3,f'/two_body_Coulomb/{i}/fits/{j}/ratio_to_Coulomb','.6f')
 for i,row in enumerate(data(work)['TT']):
  if row['h']==.4 and row['name'].endswith('e0p0002_w0p4'):
   add('TT-'+row['state']+'-raw',work,f'/TT/{i}/max_abs_raw_work_residual_over_work','.6g')
   add('TT-'+row['state']+'-matched',work,f'/TT/{i}/matched_flat/max_abs_subtracted_work_residual_over_work','.6g')
 for i,row in enumerate(data(forces)['rows']):
  if row['name'] in ['3d_pair_charged_h0p6_v0p2_s1','3d_pair_charged_h0p6_v0p2_s-1']:
   for j,part in enumerate(row['partitions']):
    if part['side']==1:add('JxB-'+('parallel' if row['name'].endswith('_s1') else 'antiparallel'),forces,f'/rows/{i}/partitions/{j}/magnetic_force/0','.7g')
 for i,row in enumerate(data(b3)['self_binding']):
  j=len(row['rows'])-1
  for field in ['kappa','ADM_over_Eflat','center_lapse']:add('binding-'+row['state'].replace('_','-')+'-'+field.replace('_','-'),b3,f'/self_binding/{i}/rows/{j}/{field}', '.6g')
 for group,criteria,label in [('deflection_fits',{'outer_over_b':1000,'min_b_over_wall':20,'order':3},'deflection'),('Shapiro_fits',{'outer_over_flat_b':32,'min_b_over_wall':20,'order':3},'endpoint'),('orbital_precession_fits',{'eccentricity':.3,'min_p_over_wall':30,'order':3},'orbit')]:
  ix=next(i for i,r in enumerate(data(b3)[group]) if all(r[k]==v for k,v in criteria.items()))
  count=1 if label=='endpoint' else (3 if label=='deflection' else 5)
  for j in range(count):add(label+'-c'+str(j+1),b3,f'/{group}/{ix}/coefficients/{j}', '.7g')
 analytic='calculations/results/verify_optics_sympy.json';ai=next(i for i,x in enumerate(data(analytic)['checks']) if x['id']=='endpoint-c1-32');add('endpoint-exact-c1',analytic,f'/checks/{ai}/value','.7g',qualification='New analytic Eq. (16) value, not a saved numerical fit.')
 fit=numbers['endpoint-c1'];add('endpoint-c1-percent-error',fit['source'],fit['pointer'],'.2f',operation={'kind':'relative_percent','reference_source':analytic,'reference_pointer':f'/checks/{ai}/value'},qualification='Percent departure of the saved fit from the analytic fixed-endpoint value.')
 prose=[]
 for filename,queries in [('path_b_stage1_b1_opus_review.md',['0.715','1.3e','Relative residual']),('path_b_stage2_b2_opus_review_r1.md',['1.8e-11']),('path_b_stage3_b3_opus_review.md',['0.844','1.0012','0.9958','20–22','3.475085','0.13','177.1471','2.8e-8','4.6e-9','0.412'])]:
  src='evidence/software/stage1_solver/reports/'+filename;lines=(root/src).read_text().splitlines()
  for query in queries:
   matches=[{'line':i+1,'verbatim':line} for i,line in enumerate(lines) if query in line]
   if matches:prose.append({'query':query,'source':src,'source_sha256':sha(root/src),'matches':matches,'use':'Rounded scoped prose measurement, not a new fit or unqualified global precision bound.'})
 write(out/'NUMBER_PROVENANCE.json',{'baseline':BASE,'numbers':numbers,'prose_measurements':prose,'policy':'Measured decimals are formatted from exact saved JSON literals. Analytic constants and stipulated parameters are separately identified in the text.'})
 (out/'numbers.tex').write_text('% Generated from immutable JSON literals.\n'+r'\newcommand{\N}[1]{\csname num@#1\endcsname}'+'\n'+''.join(r'\expandafter\def\csname num@'+key+r'\endcsname{'+row['display_tex']+'}\n' for key,row in numbers.items()))
 selected=[]
 for row in data(b2)['selection']:
  source=MEAS+row['source']['path'].split('_measurements/',1)[1];idx=row['source']['row'];raw=data(source)['rows'][idx]
  selected.append({'state':row['state_id'],'source':source,'source_sha256':sha(root/source),'pointer':f'/rows/{idx}','values':{k:str(raw[k]) for k in ['E_hat','Q_hat','Qp_hat','Qm_hat','I_grad','I_pot','I_kin','I_E_full','I_E_tail','alpha','R','wp','wm']}})
 write(out/'calculations/verification_inputs.json',{'baseline':BASE,'saved_states':selected,'source_manifest_sha256':sha(root/'SOURCE_MANIFEST.json')})
if __name__=='__main__':main()
