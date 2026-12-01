#!/usr/bin/env python3
"""Select and serialize existing numbers. No physics solver imports or execution."""
import argparse,json,hashlib,math
from pathlib import Path
from decimal import Decimal, getcontext
getcontext().prec=100

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
 a=argparse.ArgumentParser();a.add_argument('--input',type=Path,required=True);a.add_argument('--output',type=Path,required=True);a.add_argument('--tex-output',type=Path,required=True);a=a.parse_args()
 cfg=json.loads(a.input.read_text());root=a.input.resolve().parent;entries=[];macros=[]
 claims=json.loads((root/'CLAIM_EVIDENCE.json').read_text())['claims']
 def supports(c,source,selector):
  return source in c.get('configurations',[]) or any(e['path']==source and (selector==e['selector'] or selector.startswith(e['selector'].rstrip('/')+'/')) for e in c.get('evidence',[]))
 def enrich(row):
  linked=[c for c in claims if supports(c,row['source'],row['selector'])]
  row['claim_ids']=[c['id'] for c in linked]
  for field in ['producing_sources','configurations']:
   row[field]=sorted(set(row.get(field,[]))|{p for c in linked for p in c.get(field,[])})
  dependency_paths=set(row.get('producing_sources',[])+row.get('configurations',[])+row.get('input_paths',[]))
  row['dependency_sha256']={p:sha(root/p) for p in sorted(dependency_paths)}
  if row.get('supplement_manifest'):row['supplement_manifest_sha256']=sha(root/row['supplement_manifest'])
  if not row['claim_ids']:raise ValueError('Number lacks claim mapping: '+row['id'])
  return row
 for spec in cfg['numbers']:
  path=root/spec['source'];data=json.loads(path.read_text(),parse_float=str,parse_int=str)
  selector=spec['selector'];node=data
  for part in selector.strip('/').split('/'):
   node=node[int(part)] if isinstance(node,list) else node[part.replace('~1','/').replace('~0','~')]
  literal=str(node);v=Decimal(literal)
  if spec.get('transform')=='one_minus':v=Decimal(1)-v
  if spec.get('transform')=='percent':v=Decimal(100)*v
  if spec.get('transform')=='absolute':v=abs(v)
  fmt=spec.get('format','.6g');rounded=format(v,fmt)
  tex=rounded
  if 'e' in rounded.lower():
   mant,exp=rounded.lower().split('e');tex=mant+r'\times10^{'+str(int(exp))+'}'
  row=dict(spec,original_literal=literal,derived_literal=str(v),rounded_display=rounded,tex=tex,source_sha256=sha(path))
  row=enrich(row)
  entries.append(row);macros.append(r'\expandafter\def\csname number@'+spec['id']+r'\endcsname{'+tex+'}')
  print(json.dumps(row),flush=True)
  if not v.is_finite():raise ValueError('nonfinite selected value after emission')
 notes=json.loads((root/'static_number_notes.json').read_text())
 for note in notes['structural_and_imposed_numbers']:
  note.setdefault('evidence_scope','frozen baseline or exact structural identity')
  if note['id']=='sharp-run-count':note['display']='Five frozen sharp runs at two resolutions; the separate author supplement adds a third mesh';note['limitation']='The frozen subset supplies no three-level order; new estimates use the separately inventoried coarse controls.'
  if note['id']=='analytic-constants':note['limitation']='Exact structural coefficients hold under the stipulated laws. E=hbar omega enters only the explicitly conditional observational conversions; the PDE remains classical.'
  if note['id']=='four-box-numbers':note['display']=note['display'].replace(' .02',' 0.02').replace(' .484346',' 0.484346')
 notes['structural_and_imposed_numbers'] += [dict(id='post-baseline-control-inventory',display='Prior supplement: four standard-Maxwell controls, fifteen optical evolutions and three attachment diagnostics; separate Pass 5 fixed-k, cusp and analytic controls',source='OPTION_B_MANIFEST.json',selector='/controls',units='counts',kind='explicit supplement inventory',selection_rule='Four B1 runs; four post-baseline fitted-sharp runs, ten graded-width runs and one binary-assignment run; three post-baseline attachment runs. Modal reconstruction/eigenproblems, spectral quadrature, summaries and CAS are separately inventoried',statistic_window='completed stored-result inventory',limitation='Author-written post-baseline controls, not independently reviewed; process exit dispositions are reported separately'),dict(id='paired-CAS-inventory',display='Separate paired symbolic layers: 116 original, 40 Pass 4 27 Pass 5 and 31 Pass 6',original_literal='116+40+27+31',source='calculations/verification_summary.json',selector='/checks',additional_source='calculations/option_b/pass4/analytics/verification_summary.json',additional_selector='/checks',additional_pass5_source='calculations/option_b/pass5/analytics/verification_summary.json',additional_pass5_selector='/checks',additional_pass6_source='calculations/option_b/pass6/analytics/verification_summary.json',additional_pass6_selector='/checks',units='counts of four separate layers',kind='mechanical coverage inventory',selection_rule='116, 40 and 27 unchanged checks plus 31 Pass 6 checks; matching engine names and empty unresolved lists in each layer',statistic_window='completed author-written symbolic verification',limitation='Zero residual verifies the supplied algebra, not the physical law or an independent review') ]
 figs=json.loads((root/'figures/FIGURE_DATA.json').read_text())
 extrema=[]
 for family,fields in [('em_', ['max_absolute_energy_error','max_relative_energy_error','max_momentum_norm_error','max_relative_Gauss','max_magnetic_Gauss','max_longitudinal_W_kinetic']),('sharp',['max_relative_energy_error','max_strip_flux_closure','max_far_flux_closure','max_boundary_energy_fraction','max_checkerboard_kinetic_over_E0','net_far_flux_over_E0'])]:
  for field in fields:
   candidates=[r for r in entries if r['id'].endswith('-'+field) and (r['id'].startswith('em_') if family=='em_' else r['id'].split('-')[0] in ['uniform','thin','thick','ufine','fine'])]
   selected=max(candidates,key=lambda r:Decimal(r['original_literal']))
   extrema.append(dict(selected,selection_rule='maximum of the saved run diagnostics over '+('all seven EM runs' if family=='em_' else 'all five sharp runs'),candidate_ids=[r['id'] for r in candidates],manuscript_display=selected['rounded_display'],note='Selection only; no time evolution or recalculation of diagnostics. Signed net far flux is a maximum, not a maximum absolute value.'))
   ex=extrema[-1];ex['id']='extreme-'+('em' if family=='em_' else 'sharp')+'-'+field
   entries.append(dict(ex));macros.append(r'\expandafter\def\csname number@'+ex['id']+r'\endcsname{'+ex['tex']+'}')
   print(json.dumps(ex),flush=True)
 a.output.write_text(json.dumps({'baseline_commit':cfg['baseline_commit'],'export_source_sha256':sha(Path(__file__)),'selection_spec_sha256':sha(a.input),'claim_evidence_sha256':sha(root/'CLAIM_EVIDENCE.json'),'static_notes_sha256':sha(root/'static_number_notes.json'),'numbers':entries,'reported_extrema':extrema,'figure_numbers':figs['numbers'],'figure_reference_curves':figs.get('reference_curves',[]),'report_only_numbers':notes['report_only_numbers'],'structural_and_imposed_numbers':notes['structural_and_imposed_numbers'],'conventions':cfg['conventions'],'unavailable_quantities':cfg['conventions'].get('supplement_unavailable_quantities',[]),'supplement_manifest':{'path':'OPTION_B_MANIFEST.json','sha256':sha(root/'OPTION_B_MANIFEST.json'),'review_status':'author-written post-baseline supplement; not yet independently reviewed'}},indent=2)+'\n')
 a.tex_output.write_text('% Generated from frozen evidence and separately inventoried stored supplement results. Do not hand edit.\n'+r'\newcommand{\val}[1]{\csname number@#1\endcsname}'+'\n'+'\n'.join(macros)+'\n')
if __name__=='__main__':main()
