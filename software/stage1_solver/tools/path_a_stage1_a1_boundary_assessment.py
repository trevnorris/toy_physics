"""Final retained boundary-job comparisons; no new catalog or static grid."""
import json,re
from pathlib import Path
import mpmath as mp
import sympy as sy
mp.mp.dps=100;D=Path('research/pde_ledger_v3/_measurements/path_a_stage1_a1_data');out={};journal=(D/'capped_boundary_assessment.raw.jsonl').open('x')
def emit(k,v):
 out[k]=v;journal.write(json.dumps({'key':k,'value':v})+'\n');journal.flush();print(json.dumps({'key':k,'value':v}),flush=True)
def num(x):return mp.mpf(str(sy.N(sy.sympify(re.sub(r'`+[0-9.]*','',str(x)).replace('*^','e'),rational=True),100)))
def txt(x):return mp.nstr(x,85)
annuli=[]
for i in range(1,7):
 name=f'sharp_annular_catalog_wolfram_pop{i:02d}';wl=json.loads((D/(name+'.json')).read_text());cat=json.loads((D/f'sharp_annular_catalog_pop{i:02d}.json').read_text());rows=[r for k,r in wl.items() if k.startswith('case') and k.endswith('_raw')];messages=[{'stream':s,'line':j,'text':line} for s in ['stdout','stderr'] for j,line in enumerate((Path('_scratch/s11c')/('path_a_stage1_a1_'+name)/s).read_text().splitlines(),1) if '::' in line];margins={key:[num(row[key]) for row in rows] for key in ['Rouche_margin','simple_pole_margin','unit_disk_sector_margin']}
 emit(name+'_raw',{'catalog_coverage':cat['coverage'],'verification_coverage':wl['coverage'],'kernel_messages':wl['kernel_messages'],'literal_messages':messages,'independent_margins':{key:list(map(txt,values)) for key,values in margins.items()}})
 row={'population_index':i,'population':cat['scope']['population'],'catalog_records':len(cat['catalog']),'independent_verification_records':len(rows),'minimum_independent_margins':{key:txt(min(values)) for key,values in margins.items()},'every_independent_margin_positive':all(min(values)>0 for values in margins.values()),'zero_messages':not messages and int(wl['kernel_messages']['count'])==0,'first_exterior_contours_reconciled':cat['coverage']['all_first_exterior_counts_reconciled']};emit(name+'_assessment',row);annuli.append(row)
static=json.loads((D/'sharp_static_pop02_final_capped.json').read_text());controls=[];rows=[]
for i in range(13):
 record=static[f'r{i}_comparison'];emit(f'static_r{i}_raw',{'order24':static[f'r{i}_order24'],'order48':static[f'r{i}_order48'],'comparison':record,'analytic_parts':static[f'r{i}_analytic_parts']});controls.extend(abs(mp.mpf(x)) for x in record['quadrature_order_difference']);rows.append(static[f'r{i}_order48'])
emit('static_assessment',{'population':static['scope']['population'],'coverage':static['coverage'],'maximum_observed_order_difference':txt(max(controls)),'total_error_certificate':False,'rows':rows,'UV_transition':static['UV_transition']})
emit('coverage',{'annuli_pop01_through06':annuli,'no_new_pop07_through15':True,'retained_static_complete':True,'static_completion_scope':'Final user cap r0-r12 only; r13-r16 stopped and preserved','all_independent_annular_checks_strict_and_clean':all(r['every_independent_margin_positive'] and r['zero_messages'] and r['first_exterior_contours_reconciled'] and r['catalog_records']==r['independent_verification_records'] for r in annuli)})
(D/'capped_boundary_assessment.json').write_text(json.dumps(out,indent=2)+'\n');journal.close()
