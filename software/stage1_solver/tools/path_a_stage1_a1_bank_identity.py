"""Recover omitted real-bank chart labels from the original contour evidence."""
import json,re
from fractions import Fraction as F
from pathlib import Path
import mpmath as mp
import sympy as sy
mp.mp.dps=100;d=Path('research/pde_ledger_v3/_measurements/path_a_stage1_a1_data');out={};records=[];comparison=json.loads((d/'response_crosschecks.json').read_text())
def emit(k,v):
 out[k]=v;(d/'bank_identity.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
emit('scope',{'method':'Exact rational comparison of the saved decimal root coordinate against original certified bank-isolation brackets. No root is relocated or fitted to a verification value.','repair':'Supplementary chart metadata; all original catalogs, counts, kernels and verification outputs are preserved.'})
nonbank=[]
for path in sorted((d/'r2_complete_catalogs').glob('*_pop[0-9][0-9].json')):
 data=json.loads(path.read_text());census={};sources=[]
 for name in data['scope']['source_catalogs']:
  source=json.loads((d/(name+'.json')).read_text())
  for raw in source['scope']['census_inputs']:
   if raw not in sources:sources.append(raw);census.update(json.loads(Path(raw).read_text()))
 for key,row in data.items():
  if not key.endswith('_catalog') or 'root_records' not in row:continue
  for i,root in enumerate(row['root_records']):
   ckey=key+'_root'+str(i)
   if root.get('location')!='isolated real bank pole':
    nonbank.append(mp.mpf(comparison[ckey]['relative_residue_difference']));continue
   x=F(root['z_over_Lambda2']['real']);matches=[];base=key[:-len('_catalog')]
   for name,entry in census.items():
    if name.startswith(base+'_bank') and isinstance(entry,dict) and entry.get('isolated'):
     candidate=entry['candidate'];lower,upper=map(F,candidate['real_z_bracket'])
     if lower<=x<=upper:matches.append({'source_key':name,'bank':candidate['bank'],'bracket':candidate['real_z_bracket'],'certificate':entry})
   record={'key':ckey,'catalog_key':key,'root_index':i,'regulator':data['scope']['regulator'],'population':data['scope']['population'],'root':root,'matches':matches,'census_inputs':sources};records.append(record);emit(ckey,record)
   if len(matches)!=1:raise RuntimeError('Bank chart is not uniquely identified from preserved contour evidence.')
emit('coverage',{'bank_roots':len(records),'nonbank_roots':len(nonbank),'nonbank_max_relative_residue_difference':mp.nstr(max(nonbank),85),'bank_labels_recovered':True})
