#!/usr/bin/env python3
"""Integrity/coverage validation, not an expected-physics-answer test."""
import argparse,hashlib,json,re,subprocess
from pathlib import Path
from fractions import Fraction

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
 p=argparse.ArgumentParser();p.add_argument('--input',required=True);p.add_argument('--output',required=True);p.add_argument('--skip-build',action='store_true');a=p.parse_args();root=Path(a.input).resolve();out=Path(a.output).resolve();out.mkdir(parents=True,exist_ok=True);checks=[]
 def check(name,condition,detail=None):checks.append({'id':name,'ok':bool(condition),'detail':detail})
 def read(path):return json.loads((root/path).read_text())
 manifest=read('SOURCE_MANIFEST.json');check('baseline',manifest['baseline_commit']=='e3c81cde406460a86b25678e42a64454a8d12e36');check('selection_manifest',read('SOURCE_SELECTION.json')==manifest)
 for row in manifest['files']:
  f=root/'evidence'/row['path'];check('source:'+row['path'],f.is_file() and sha(f)==row['sha256'] and f.stat().st_size==row['bytes'])
 check('immutable_guard',sha(root/'scripts/s11c_guarded_run.py')==sha(root/'evidence/scripts/s11c_guarded_run.py'))
 close=read('evidence/research/pde_ledger_v3/_measurements/unified_1pn_stage2_closeout.json');pins=0
 for run in close['stage1']['run_hash_validation']:
  for path,pin in run['pins'].items():
   f=root/'evidence'/path;check('stage1:'+run['stage1_run']+':'+path,f.is_file() and sha(f)==pin['expected']);pins+=1
 stage2pins=0
 for run in close['runs']:
  for path,digest in run['sha256'].items():
   if not isinstance(digest,str):raise ValueError('Unexpected pin shape')
   f=root/'evidence'/path;historical=close['metadata_refresh'].get('historical_report_inputs',{}).get(path)
   if historical and sha(f)!=digest:
    check('stage2:'+run['name']+':'+path,historical['sha256']==digest and sha_bytes(historical['literal_text'])==digest,{'basis':'embedded historical report snapshot','current_baseline_sha256':sha(f),'historical_sha256':digest})
   else:check('stage2:'+run['name']+':'+path,f.is_file() and sha(f)==digest,{'basis':'immutable baseline file'})
   stage2pins+=1
 check('historical_run_count',len(close['stage1']['run_hash_validation'])==15 and len(close['runs'])==4)
 comparison=read('calculations/results/verification_summary.json');ids={r['id'] for r in comparison['checks']};check('paired_no_unresolved',not comparison['unresolved'] and comparison['counts']['agree']==comparison['counts']['compared'])
 for name,digest in comparison['sources'].items():check('paired_source:'+name,sha(root/'calculations/results'/name)==digest)
 pairs=[('sympy_corrected.json','verify_sympy.py','verification_config.json'),('wolfram_final.json','verify_wolfram.wl','verification_config.json'),('supplement_sympy_final.json','verify_supplement_sympy.py','dimension_spec.json'),('supplement_wolfram_complete.json','verify_supplement_wolfram.wl','dimension_spec.json'),('display_sympy_final.json','verify_display_sympy.py','verification_config.json'),('display_wolfram_final.json','verify_display_wolfram.wl','verification_config.json')]
 for output,source,inp in pairs:
  blob=read('calculations/results/'+output);check('engine_complete:'+output,blob['complete']);check('engine_code:'+source,blob['source_sha256']==sha(root/'calculations'/source));check('engine_input:'+source,blob['input_sha256']==sha(root/'calculations'/inp))
 spec=read('calculations/dimension_spec.json');dimrows={r['id']:r['expression'] for r in read('calculations/results/supplement_sympy_final.json')['rows']};dimchecks=[]
 for row in spec['checks']:
  left=[dimrows['dim.'+row['id']+'.lhs.'+str(i)] for i in range(5)];right=[dimrows['dim.'+row['id']+'.rhs.'+str(i)] for i in range(5)];invalid=row['equation']=='negative_control';same=left==right;check('dimensional:'+row['id'],same!=invalid,{'lhs':left,'rhs':right,'deliberate_invalid':invalid});dimchecks.append({'id':row['id'],'lhs':left,'rhs':right,'compatible':same,'deliberate_invalid':invalid})
 inherited_checked=0
 for i,row in enumerate(spec['inherited']):
  if 'expression' in row:
   from fractions import Fraction
   normalize=lambda x:Fraction(str(x).replace(' ','').replace('(','').replace(')',''))
   got=[dimrows['inherited.'+str(i)+'.'+str(j)] for j in range(5)]
   check('inherited_dimension:'+row['name'],[normalize(x) for x in got]==[normalize(x) for x in row['rhs']],{'computed':got,'expected_dimensions':row['rhs']});inherited_checked+=1
 catalog=read('EQUATIONS.json');equations={r['id']:r for r in catalog['equations']};text='\n'.join((root/f).read_text() for f in ['manuscript.tex','appendices.tex']);used=re.findall(r'\\Eq\{([^}]+)\}',text);check('all_displays_used',set(used)==set(equations),{'unused':sorted(set(equations)-set(used)),'unknown':sorted(set(used)-set(equations))});check('no_uncatalogued_displays',not re.search(r'\\\[|\\begin\{(?:equation|align|gather)',text))
 coverage=[];families={r['equation'] for r in spec['checks']}
 for key,row in equations.items():
  matched={prefix:sorted(i for i in ids if i.startswith(prefix)) for prefix in row['cas_prefixes']};check('display_cas:'+key,bool(matched) and all(matched.values()),matched);check('display_dimensions:'+key,bool(row['dimension_families']) and all(f in families for f in row['dimension_families']));check('display_literal:'+key,row['tex'] in (root/'equations'/(key+'.tex')).read_text());coverage.append({'equation':key,'status':row['status'],'paired_records':matched,'dimension_checks':[r['id'] for r in spec['checks'] if r['equation'] in row['dimension_families']]})
 inventory=read('STAGE2_DISPLAY_INVENTORY.json');check('stage2_inventory_source',sha(root/inventory['source'])==inventory['source_sha256']);literal=re.findall(r'\\\[(.*?)\\\]',(root/inventory['source']).read_text(),re.S);check('stage2_inventory_count',len(literal)==len(inventory['displays']))
 for actual,row in zip(literal,inventory['displays']):check('stage2_display:'+str(row['ordinal']),sha_bytes(actual)==row['sha256'] and all(e in equations for e in row['paper3_equations']))
 numbers=read('NUMBER_PROVENANCE.json')['numbers'];macros=re.findall(r'\\val\{([^}]+)\}',text);check('number_macros_known',all(k in numbers for k in macros),sorted(set(macros)-set(numbers)))
 for key,row in numbers.items():
  if 'source_sha256' in row:check('number_source:'+key,sha(root/row['source'])==row['source_sha256'])
  check('number_display:'+key,r'\csname number-'+key+r'\endcsname{'+row['display_tex']+'}' in (root/'numbers.tex').read_text())
 check('no_empirical_decimal_literals',not re.search(r'(?<![A-Za-z0-9])\d+\.\d+',text.split(r'\begin{document}',1)[-1]),re.findall(r'(?<![A-Za-z0-9])\d+\.\d+',text.split(r'\begin{document}',1)[-1]))
 for key,expected_count in [('dimension-positive',sum(r['equation']!='negative_control' for r in spec['checks'])),('dimension-invalid',sum(r['equation']=='negative_control' for r in spec['checks'])),('dimension-inherited',inherited_checked),('dimension-symbols',len(spec['symbols']))]:check('dimension_count_macro:'+key,int(numbers[key]['full_literal'])==expected_count)
 for row in read('CLAIM_EVIDENCE.json')['claims']:
  for evidence in row['evidence']:
   check('claim_hash:'+row['id']+':'+evidence['path'],sha(root/evidence['path'])==evidence['sha256'])
   pointers=evidence['pointers'];check('claim_nonempty_pointers:'+row['id']+':'+evidence['path'],bool(pointers) and all(pointers))
   blob=read(evidence['path']);resolved=[]
   for pointer in pointers:
    value=blob
    for part in pointer:value=value[part]
    resolved.append(value)
   if 'record_ids' in evidence:check('claim_paired_ids:'+row['id'],[v['id'] for v in resolved]==evidence['record_ids'] and all(v['agrees'] for v in resolved))
  check('claim_equations:'+row['id'],all(eq in equations for eq in row['equations']))
 classes={'derived_algebra','numerical_quadrature','shared_formula_evaluation','structural_or_convention','dimensional_component'}
 check('paired_classification_complete',all(r.get('record_class') in classes and r.get('classification_reason') for r in comparison['checks']))
 check('paired_layer_counts',sum(comparison['counts']['by_layer'].values())==len(comparison['checks']))
 check('paired_class_counts',all(sum(r['record_class']==key for r in comparison['checks'])==value for key,value in comparison['counts']['by_class'].items()))
 ledger=read('PARAMETER_LEDGER.json');check('ledger_schema',ledger.get('schema_version')==2 and all(isinstance(r,dict) and r.get('class') in {'stipulated','conditional_deduction','exclusion','p4_obligation'} and all(r.get(key) for key in ['id','paper','premise','consequence','calibrated_to','out_of_sample','independent_test']) for r in ledger['rows']))
 check('ledger_categories',set(r['class'] for r in ledger['rows'])=={'stipulated','conditional_deduction','exclusion','p4_obligation'})
 check('presentation_dimension_aliases',all(alias in spec['symbols'] for alias in catalog['presentation_aliases'].values()))
 active=set(p.name for p in (root/'calculations/results').glob('*.json'));expected=set(comparison['sources'])|{'verification_summary.json','VERIFICATION_RUNS.json'};check('only_selected_result_files',active==expected,sorted(active-expected))
 notes=read('reviews/ROUND1_NUMERIC_NOTES.json');check('review_numeric_note_source',sha(root/notes['source'])==notes['source_sha256'])
 figures=read('figures/FIGURE_MANIFEST.json');check('figure_code',figures['renderer_sha256']==sha(root/'render_figures.py'))
 for f,digest in figures['inputs'].items():check('figure_input:'+f,sha(root/f)==digest)
 for row in figures['figures']:check('figure:'+row['file'],sha(root/row['file'])==row['sha256'])
 for run in read('calculations/results/VERIFICATION_RUNS.json')['runs']:
  inv=run['invocation'];limits=run['effective-limits'];check('guard:'+run['name'],run.get('engine_exit_code',run['child-outcome']['exitCode'])==0 and limits['memory.swap.max']=='0' and inv['wallDeadlineSeconds'] is None and inv['inactivityDeadlineSeconds'] is None and inv['seconds']==0 and '--input' in run['command'] and '--output' in run['command'])
  check('run_output:'+run['name'],sha(root/run['output'])==run['output_sha256'])
 comp=read('calculations/results/VERIFICATION_RUNS.json')['comparator_run'];inv=comp['invocation'];limits=comp['effective-limits']
 check('comparator_guard',comp['exit_code']==0 and comp['child-outcome']['exitCode']==0 and limits['memory.swap.max']=='0' and inv['wallDeadlineSeconds'] is None and inv['inactivityDeadlineSeconds'] is None and inv['seconds']==0 and '--input' in comp['command'] and '--output' in comp['command'])
 check('comparator_source',comp['source_sha256']==sha(root/'calculations/compare_engines.py'))
 check('comparator_output',comp['output_sha256']==sha(root/comp['output']))
 check('comparator_inputs',comp['input_sha256']==comparison['sources'])
 check('round2_literal_report',sha(root/'reviews/round2_opus_report.md')=='dc9689accbb5ec86b1279b2bc0842f33b184611b6b5a87c3a99c6d040db03be1')
 check('prior_ai_review_literal_report',sha(root/'reviews/external_physics_report.md')=='e7ba3cb5b7ad3ecda051eaaa83a78c28ae614b1cca3e3ab7f0856cfa8192251b')
 polish=read('reviews/FINAL_POLISH_INPUTS.json')
 check('ai_review_round2_literal',sha(root/'reviews/ai_physics_review_round2.md')==polish['ai_review_round2_sha256'])
 for name,digest in polish['calculations'].items():check('final_polish_unchanged:'+name,sha(root/name)==digest)
 appendix=(root/'appendices.tex').read_text()+'\n'+(root/'tables/ledger.tex').read_text()+'\n'+(root/'tables/notation.tex').read_text()
 check('appendix_process_metadata_removed',not re.search(r'e3c81cde|93383407|SCOPED CLEAR|REVISE|Round [123]|Stage [12]|\b(?:B1|N2|N3|N8|R3|R4)\b|external physics referee|radius.three|step ten',appendix))
 check('appendix_reproducibility_pointer','REPRODUCIBILITY.md' in appendix and r'SOURCE\_MANIFEST.json' in appendix)
 obs=read('OBSERVATIONAL_INPUTS.json');solar=obs['sources']['alpha2-solar']
 check('solar_ppn_normalization',Fraction(obs['values']['alpha2-solar'])==Fraction(solar['printed_bound'])*Fraction(solar['standard_ppn_conversion_factor']) and 'FreireWex2024' in (root/'references.bib').read_text())
 for key in ['rho-ratio-q1','rho-ratio-q001']:
  number=numbers[key];paired=comparison['checks'][number['pointer'][1]]['sympy']
  check('density_ratio_full_literal:'+key,number['format']=='.1g' and Fraction(number['full_literal'].replace(' ',''))==Fraction(paired.replace(' ','')))
 config=read('calculations/verification_config.json')
 for key,pin in config['path1_input_provenance'].items():
  value=read(pin['source'])
  for part in pin['pointer']:value=value[part]
  check('path1_input_pin:'+key,sha(root/pin['source'])==pin['sha256'] and Fraction(str(value))==Fraction(config['path1_inputs'][key]))
 literature=read('LITERATURE_VERIFICATION.json');check('path1_primary_source_records',all(r.get('urls') and r.get('locator') and r.get('access') and r.get('checked') for r in literature['records']))
 maintext=(root/'manuscript.tex').read_text().split(r'\section{Question',1)[1].split(r'\appendix',1)[0]
 check('main_text_process_metadata_removed',not re.search(r'e3c81cde|Stage [12]|SCOPED CLEAR|REVISE|Round [123]|\b(?:B1|N2|N3|N8|R3|R4)\b|hash pins|frozen|saved live',maintext))
 record=numbers['TT-absolute-precursor-exponent'];check('precursor_local_provenance',record['source'].startswith('evidence/') and len(record.get('pointers',[]))==12 and bool(record.get('operation')) and len(record.get('operands',[]))==3)
 # Names are explicitly disambiguated; this lint is additional to human notation review.
 check('eta_not_mass_ratio',not re.search(r'\\eta\s*=\s*(?:m_1|\\nu)',text));check('gamma_no_bare',not re.search(r'(?<!c_)\\gamma(?!_|[A-Za-z])',text));check('no_target_assertions',all(not re.search(r'\bassert\b|\bAssert\[', (root/'calculations'/f).read_text()) for f in [p[1] for p in pairs]))
 citekeys=set(k for match in re.findall(r'\\cite\{([^}]+)\}',text) for k in match.split(','));bibkeys=set(re.findall(r'@\w+\{([^,]+),',(root/'references.bib').read_text()));check('citation_keys',citekeys<=bibkeys)
 if not a.skip_build:
  log=(root/'build/manuscript.log').read_text();check('latex_no_errors',not re.search(r'^!|Fatal error|Undefined control sequence',log,re.M));check('latex_no_overfull','Overfull' not in log);check('latex_no_warnings',not re.search(r'Warning:|Underfull',log));check('latex_references_resolved',not re.search(r'undefined|multiply defined|Rerun to get',log));info=(root/'build/pdfinfo.txt').read_text();pages=int(re.search(r'Pages:\s+(\d+)',info)[1]);check('pdf_matches_build',sha(root/'manuscript.pdf')==read('build/BUILD_RESULT.json')['pdf_sha256'])
 else:pages=None
 result={'baseline':manifest['baseline_commit'],'scope':'Author integrity and mapped coverage validation; not independent scientific review','counts':{'checks':len(checks),'passed':sum(r['ok'] for r in checks),'source_files':len(manifest['files']),'stage1_pins':pins,'stage2_pins':stage2pins,'historical_runs_preserved':19,'paired_records':comparison['counts']['compared'],'paired_by_layer':comparison['counts']['by_layer'],'paired_by_class':comparison['counts']['by_class'],'display_equations':len(equations),'stage2_methods_displays':len(literal),'positive_dimensions':sum(not r['deliberate_invalid'] for r in dimchecks),'invalid_controls':sum(r['deliberate_invalid'] for r in dimchecks),'inherited_dimensions_recomputed':inherited_checked,'symbols':len(spec['symbols']),'number_macros':len(numbers),'claims':len(read('CLAIM_EVIDENCE.json')['claims']),'vector_figures':len(figures['figures']),'pdf_pages':pages},'checks':checks,'failures':[r for r in checks if not r['ok']]}
 (out/'VALIDATION.json').write_text(json.dumps(result,indent=2)+'\n');(out/'DISPLAY_COVERAGE.json').write_text(json.dumps(coverage,indent=2)+'\n');(out/'DIMENSION_RESULTS.json').write_text(json.dumps(dimchecks,indent=2)+'\n');print(json.dumps({'counts':result['counts'],'failures':result['failures']}))
 if result['failures']:raise SystemExit(1)
def sha_bytes(text):return hashlib.sha256(text.encode()).hexdigest()
if __name__=='__main__':main()
