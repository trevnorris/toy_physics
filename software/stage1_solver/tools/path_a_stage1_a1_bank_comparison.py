"""Seal supplementary bank labels and compare the matching independent charts."""
import json,re
from pathlib import Path
import mpmath as mp
import sympy as sy
mp.mp.dps=100;d=Path('research/pde_ledger_v3/_measurements/path_a_stage1_a1_data');out={};bank=json.loads((d/'bank_identity.json').read_text());wl=json.loads((d/'r2_bank_verify_wolfram.json').read_text());first=json.loads((d/'response_crosschecks.json').read_text());folder=d/'r2_labeled_catalogs';folder.mkdir(exist_ok=False)
def emit(k,v):out[k]=v;(d/'bank_comparison.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
def number(x):
 e=sy.sympify(re.sub(r'`[0-9.]*','',x).replace('*^','e'),locals={'I':sy.I});return mp.mpc(str(sy.N(sy.re(e),100)),str(sy.N(sy.im(e),100)))
absolute=[];relative=[];displacements=[]
for key,row in wl.items():
 if row.get('selected_by_original_contour')!='True':continue
 error=abs(number(row['residue_difference']));ratio=error/abs(number(row['Wolfram_residue']));shift=abs(number(row['Newton_displacement']));absolute.append(error);relative.append(ratio);displacements.append(shift);emit(key,{'operands':row,'absolute_residue_difference':mp.nstr(error,85),'relative_residue_difference':mp.nstr(ratio,85),'absolute_Newton_displacement':mp.nstr(shift,85)})
emit('bank_comparison',{'roots':len(relative),'max_absolute_residue_difference':mp.nstr(max(absolute),85),'max_relative_residue_difference':mp.nstr(max(relative),85),'max_absolute_Newton_displacement':mp.nstr(max(displacements),85),'kernel_messages':wl['kernel_messages']})
for path in sorted((d/'r2_complete_catalogs').glob('*_pop[0-9][0-9].json')):
 data=json.loads(path.read_text());added=[]
 for key,row in data.items():
  if not key.endswith('_catalog') or 'root_records' not in row:continue
  for i,root in enumerate(row['root_records']):
   lookup=key+'_root'+str(i)
   if root.get('location')=='isolated real bank pole':
    match=bank[lookup]['matches'][0];root['analytic_bank']=match['bank'];root['bank_certificate_key']=match['source_key'];root['bank_certificate_inputs']=bank[lookup]['census_inputs'];root['chart_verification']='r2_bank_verify_wolfram.json#'+lookup+'_bank'+str(match['bank']);added.append(lookup)
   else:
    prior=first[lookup];absolute.append(mp.mpf(prior['absolute_residue_difference']));relative.append(mp.mpf(prior['relative_residue_difference']));displacements.append(mp.mpf(prior['absolute_Newton_displacement']))
 data['scope']['supplementary_bank_metadata']={'source_catalog':str(path),'source_local_disks':str(path.with_name(path.stem+'_disks.json')),'originals_preserved':True,'bank_label_source':'bank_identity.json','independent_verifications':['r2_response_verify_wolfram.json','r2_bank_verify_wolfram.json']};target=folder/path.name;target.write_text(json.dumps(data,indent=2)+'\n');emit('labeled_'+path.stem,{'path':str(target),'bank_roots_labeled':added})
emit('all_root_comparison',{'root_evaluations':len(relative),'max_absolute_residue_difference':mp.nstr(max(absolute),85),'max_relative_residue_difference':mp.nstr(max(relative),85),'max_absolute_Newton_displacement':mp.nstr(max(displacements),85),'scope':'All 820 stored nonzero roots compared on the analytic chart selected by the original independent contour evidence. No coordinate or residue has been changed.'})
