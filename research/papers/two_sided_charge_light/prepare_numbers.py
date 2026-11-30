#!/usr/bin/env python3
"""Select and serialize existing numbers. No physics solver imports or execution."""
import argparse,json,hashlib,math
from pathlib import Path
from decimal import Decimal

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
 a=argparse.ArgumentParser();a.add_argument('--input',type=Path,required=True);a.add_argument('--output',type=Path,required=True);a.add_argument('--tex-output',type=Path,required=True);a=a.parse_args()
 cfg=json.loads(a.input.read_text());root=a.input.resolve().parent;entries=[];macros=[]
 for spec in cfg['numbers']:
  path=root/spec['source'];data=json.loads(path.read_text(),parse_float=str,parse_int=str)
  selector=spec['selector'];node=data
  for part in selector.strip('/').split('/'):
   node=node[int(part)] if isinstance(node,list) else node[part.replace('~1','/').replace('~0','~')]
  literal=str(node);v=Decimal(literal)
  if spec.get('transform')=='one_minus':v=Decimal(1)-v
  if spec.get('transform')=='percent':v=Decimal(100)*v
  fmt=spec.get('format','.6g');rounded=format(v,fmt)
  tex=rounded
  if 'e' in rounded.lower():
   mant,exp=rounded.lower().split('e');tex=mant+r'\times10^{'+str(int(exp))+'}'
  row=dict(spec,original_literal=literal,derived_literal=str(v),rounded_display=rounded,tex=tex,source_sha256=sha(path))
  entries.append(row);macros.append(r'\expandafter\def\csname number@'+spec['id']+r'\endcsname{'+tex+'}')
  print(json.dumps(row),flush=True)
  if not v.is_finite():raise ValueError('nonfinite selected value after emission')
 notes=json.loads((root/'static_number_notes.json').read_text())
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
 a.output.write_text(json.dumps({'baseline_commit':cfg['baseline_commit'],'numbers':entries,'reported_extrema':extrema,'figure_numbers':figs['numbers'],'report_only_numbers':notes['report_only_numbers'],'structural_and_imposed_numbers':notes['structural_and_imposed_numbers'],'conventions':cfg['conventions']},indent=2)+'\n')
 a.tex_output.write_text('% Generated from immutable saved data. Do not hand edit.\n'+r'\newcommand{\val}[1]{\csname number@#1\endcsname}'+'\n'+'\n'.join(macros)+'\n')
if __name__=='__main__':main()
