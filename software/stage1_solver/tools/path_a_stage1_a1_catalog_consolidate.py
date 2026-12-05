"""Reconcile all completed R2 catalogs and append outward local certificates."""
import json,sys
from pathlib import Path
import mpmath as mp
from path_a_stage1_a1_metric_kernel import populations
from path_a_stage1_a1_root_disks_outward import main as disk_main
mp.mp.dps=100;d=Path('research/pde_ledger_v3/_measurements/path_a_stage1_a1_data');folder=d/'r2_complete_catalogs';folder.mkdir(exist_ok=False);summary={};small=json.loads((d/'adjacent_small_roots.json').read_text());extra=json.loads((d/'roots_r2a_pop00_deflated.json').read_text())
def read(n):return json.loads((d/(n+'.json')).read_text())
def enc(z):return {'real':mp.nstr(mp.re(z),80),'imag':mp.nstr(mp.im(z),80)}
for reg in ['R2a','R2b2','R2b3']:
 for i,(pop,species) in enumerate(populations()):
  physical='roots_r2a_pop00' if reg=='R2a' and i==0 else f'roots_physical_{reg.lower()}_pop{i:02d}'
  adjacent='roots_r2a_pop00' if reg=='R2a' and i==0 else f'roots_adjacent_r2a_pop{i:02d}' if reg=='R2a' and i in [3,4,6] else f'roots_exact_adjacent_{reg.lower()}_pop{i:02d}'+('_recovered' if reg=='R2b3' and i in [12,13] else '')
  py=read(physical);adj=read(adjacent);out={'scope':{'regulator':reg,'population':pop,'source_catalogs':[physical,adjacent],'refinement_sources':['adjacent_small_roots.json','roots_r2a_pop00_deflated.json'],'coordinate_status':'High-precision estimates; certified disks and residue enclosures are in the accompanying local-certificate file.','counts':'Independent global interval-homotopy keyhole counts and exterior exclusions; origin orders are recorded separately from nonzero roots.'}}
  for src,physical_only in [(py,True),(adj,False)]:
   for key,row in src.items():
    if key in ['scope','coverage']:continue
    if ('_physical' in key)!=physical_only:continue
    if key.endswith('_catalog'):
     row=json.loads(json.dumps(row));ref=small.get(key+'_refinement')
     if ref:row['root_records']+=ref['additional_roots'];row['located_count']=ref['total'];row['count_matches']=ref['count_matches'];row['refinement']='adjacent_small_roots.json'
     ref=extra.get(key[:-len('_catalog')]+'_refinement') if reg=='R2a' and i==0 else None
     if ref:row['root_records']+=ref['additional_roots'];row['located_count']=ref['total_located'];row['count_matches']=ref['count_matches'];row['refinement']='roots_r2a_pop00_deflated.json'
     for root in row['root_records']:
      z=mp.mpc(root['z_over_Lambda2']['real'],root['z_over_Lambda2']['imag']);root['sheet']=key.split('_'+('FW' if '_FW_' in key else 'FR')+'_')[1][:-len('_catalog')];root['omega_over_cLambda']={k:{'plus':enc(mp.sqrt(mp.mpf(k)**2+z)),'minus':enc(-mp.sqrt(mp.mpf(k)**2+z)),'plus_Im_sign':int(mp.sign(mp.im(mp.sqrt(mp.mpf(k)**2+z))))} for k in ['0.01','0.1','0.5','1','2','5']}
    if key.endswith('_catalog') or key.endswith('_operands') or isinstance(row,dict) and 'identical_to' in row:out[key]=row
  name=f'{reg.lower()}_pop{i:02d}';path=folder/(name+'.json');path.write_text(json.dumps(out,indent=2)+'\n');counts={k:{'target':v['target_count'],'located':v['located_count'],'count_matches':v['count_matches']} for k,v in out.items() if k.endswith('_catalog')};summary[name]={'catalog':str(path),'counts':counts};(d/'r2_catalog_reconciliation.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps({'case':name,'counts':counts}),flush=True)
  if any(not v['count_matches'] for v in counts.values()):raise RuntimeError('Raw catalog remains incomplete: '+name)
  sys.argv=['root_disks_outward','--catalog',str(path),'--outer',str(d/'r2_outer.json'),'--output',str(folder/(name+'_disks.json'))];disk_main();cert=json.loads((folder/(name+'_disks.json')).read_text());summary[name]['local_certificate_coverage']=cert['coverage'];(d/'r2_catalog_reconciliation.json').write_text(json.dumps(summary,indent=2)+'\n')
print(json.dumps({'cases':len(summary),'uncertified':{k:v['local_certificate_coverage'] for k,v in summary.items() if v['local_certificate_coverage']['uncertified']}}),flush=True)
