#!/usr/bin/env python3
"""Mechanical evidence, selector, formatting and build validation; no physics test.

Raw inventory and diagnostics are written before the final integrity verdict.
No agreement with a physical target is asserted. Run under the supplied guard.
"""
import argparse, hashlib, json, re, subprocess, sys
from decimal import Decimal, getcontext
from pathlib import Path
sys.dont_write_bytecode=True
getcontext().prec=100

# Each immutable validation input is parsed once. At the end, every cached
# byte snapshot is compared with disk again, so reuse cannot hide changed inputs.
_BYTE_CACHE={}
_JSON_CACHE={}
def snapshot_bytes(p):
 p=p.resolve()
 if p not in _BYTE_CACHE:_BYTE_CACHE[p]=p.read_bytes()
 return _BYTE_CACHE[p]
def sha(p):return hashlib.sha256(snapshot_bytes(p)).hexdigest()
def inline_math_newlines(tex):
 # Single unescaped dollar delimiters only; displayed math is not an inline span.
 spans=re.finditer(r'(?<![\\$])\$(?!\$)(.*?)(?<![\\$])\$(?!\$)',tex,re.S)
 return [{'line':tex.count('\n',0,m.start())+1,'span':m.group(0)}
         for m in spans if '\n' in m.group(1) or '\r' in m.group(1)]
def pointer(d,p):
 for k in p.strip('/').split('/'):
  if not k:continue
  k=k.replace('~1','/').replace('~0','~');d=d[int(k)] if isinstance(d,list) else d[k]
 return d
def tex_sources(root,initial='manuscript.tex'):
 """Follow explicit local TeX inputs; generated numeric definitions are checked separately."""
 found={}
 def visit(relative):
  if relative in found:return
  path=(root/relative).resolve();path.relative_to(root)
  text=path.read_text();found[relative]=text
  for child in re.findall(r'\\input\{([^}]+)\}',text):
   if not child.endswith('.tex'):child+='.tex'
   if child!='numbers.tex':visit(child)
 visit(initial)
 return found
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--input',type=Path,required=True);ap.add_argument('--output',type=Path,required=True);a=ap.parse_args();root=a.input.resolve();out=a.output.resolve();out.mkdir(parents=True,exist_ok=True)
 errors=[];report={'scope':'Mechanical packaging, source identity, selection and formatting only; not independent scientific review.'}
 def ck(ok,msg):
  if not ok:errors.append(msg)
 def read(p,literals=False):
  key=(str((root/p).resolve()),literals)
  if key not in _JSON_CACHE:_JSON_CACHE[key]=json.loads(snapshot_bytes(root/p),**({'parse_float':str,'parse_int':str} if literals else {}))
  return _JSON_CACHE[key]
 manifest=read('SOURCE_MANIFEST.json');actual=[];hashindex={}
 ck(manifest['baseline_commit']=='3b9e18415017f3dcdee0f21771ab17ce8290fef8','wrong designated baseline')
 for f in manifest['files']:
  p=root/'evidence'/f['path'];b=p.read_bytes();h=sha(p);blob=hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()
  actual.append(dict(path=f['path'],bytes=len(b),sha256=h,git_blob=blob));hashindex.setdefault(h,[]).append(f['path'])
  ck((h,len(b),blob)==(f['sha256'],f['bytes'],f['git_blob']),'frozen evidence mismatch: '+f['path'])
  ck(not p.is_symlink(),'symlink in evidence: '+f['path'])
 ck(set(p.relative_to(root/'evidence').as_posix() for p in (root/'evidence').rglob('*') if p.is_file())=={f['path'] for f in manifest['files']},'unlisted/missing evidence files')
 report['frozen_files']=len(actual);report['frozen_bytes']=sum(x['bytes'] for x in actual)
 (out/'SOURCE_HASH_VALIDATION.json').write_text(json.dumps(actual,indent=2)+'\n')
 # Top-level active solver/reducer source pins, independent of report wording.
 pins=[];embedded=[];historical=[]
 mdir=root/'evidence/research/pde_ledger_v3/_measurements'
 for p in sorted(mdir.glob('*.json')):
  d=json.loads(p.read_text())
  if not isinstance(d,dict):continue
  if p.stem.startswith('charge_light') or p.stem=='cross_sector_dimensional_audit':
   for key in ['source_sha256','closeout_source_sha256']:
    if isinstance(d.get(key),str):
     hits=hashindex.get(d[key],[]);pins.append({'measurement':p.name,'field':key,'sha256':d[key],'frozen_sources':hits});ck(bool(hits),'unresolved producing source: '+p.name+':'+key)
  # Historical manifests also pin earlier report versions and runtime files.
  # Record all path-keyed hash references without treating those as current.
  def walk(v,where):
   if isinstance(v,dict):
    for k,x in v.items():
     if '/' in k and isinstance(x,str) and re.fullmatch('[0-9a-f]{64}',x):
      target=root/'evidence'/k
      historical.append({'manifest':p.name,'pointer':where+'/'+k.replace('/','~1'),'target':k,'recorded_sha256':x,'status':'matches snapshot' if target.is_file() and sha(target)==x else 'historical version differs' if target.is_file() else 'runtime/context reference not in selected snapshot'})
     walk(x,where+'/'+k.replace('/','~1'))
   elif isinstance(v,list):
    for i,x in enumerate(v):walk(x,where+'/'+str(i))
  walk(d,'')
  if 'recovered_A_source_snapshot' in d:
   source=d['recovered_A_source_snapshot'];h=hashlib.sha256(source.encode()).hexdigest();embedded.append({'measurement':p.name,'selector':'/recovered_A_source_snapshot','sha256':h,'recorded_sha256':d['recovered_A_source_sha256']});ck(h==d['recovered_A_source_sha256'],'recovered A embedded source hash mismatch')
 report['active_source_pins']=len(pins);report['embedded_sources']=embedded
 (out/'PROVENANCE_LINKS.json').write_text(json.dumps({'active_source_pins':pins,'historical_references':historical,'note':'Historical/context references may differ from the selected checkpoint. They are retained, not rewritten; current active producing source pins are checked separately. Runtime logs are not required by standalone reproduction.'},indent=2)+'\n')
 registry=read('NUMBER_PROVENANCE.json');ids=set();literal_count=0
 for key,path in [('export_source_sha256','prepare_numbers.py'),('selection_spec_sha256','number_selection.json'),('claim_evidence_sha256','CLAIM_EVIDENCE.json'),('static_notes_sha256','static_number_notes.json')]:ck(registry.get(key)==sha(root/path),'numeric export dependency mismatch: '+path)
 for n in registry['numbers']:
  ck(n['id'] not in ids,'duplicate number id: '+n['id']);ids.add(n['id'])
  value=pointer(read(n['source'],True),n['selector']);literal_count+=1
  ck(str(value)==n['original_literal'],'literal mismatch: '+n['id']);ck(sha(root/n['source'])==n['source_sha256'],'number source hash mismatch: '+n['id'])
  dv=Decimal(str(value))
  if n.get('transform')=='one_minus':dv=Decimal(1)-dv
  if n.get('transform')=='percent':dv=Decimal(100)*dv
  if n.get('transform')=='absolute':dv=abs(dv)
  ck(format(dv,n['format'])==n['rounded_display'],'rounding mismatch: '+n['id'])
  ck(all(n.get(k) for k in ['units','preparation','statistic_window','kind','limitation']),'number metadata missing: '+n['id'])
  for path,h in n.get('dependency_sha256',{}).items():ck(sha(root/path)==h,'number dependency hash mismatch: '+n['id']+':'+path)
 sources=tex_sources(root);tex='\n'.join(sources.values());used=re.findall(r'\\val\{([^}]+)\}',tex)
 report['tex_sources']=list(sources)
 ck(not any(ord(ch)<32 and ch not in '\n\t\r' for body in sources.values() for ch in body),'control character in TeX source')
 report['inline_math_newline_violations']=[dict(source=path,**v) for path,body in sources.items() for v in inline_math_newlines(body)]
 ck(not report['inline_math_newline_violations'],'inline $...$ math span contains a newline')
 ck(set(used)<=ids,'undefined TeX numeric macro')
 report.update(number_selections=literal_count,manuscript_number_macro_occurrences=len(used))
 byid={n['id']:n for n in registry['numbers']}
 for n in registry['reported_extrema']:
  vals=[byid[k] for k in n['candidate_ids']];largest=max(vals,key=lambda r:Decimal(r['original_literal']))
  ck(n['source']==largest['source'] and n['selector']==largest['selector'] and n['original_literal']==largest['original_literal'],'reported maximum selector mismatch: '+n['id'])
 report['explicit_global_extrema']=len(registry['reported_extrema'])
 for n in registry['report_only_numbers']:
  ck(n['text_anchor'] in (root/n['source']).read_text(),'missing report numeric anchor: '+n['id'])
  if n.get('full_precision_selector'):pointer(read(n['full_precision_source'],True),n['full_precision_selector'])
 for n in registry['structural_and_imposed_numbers']:pointer(read(n['source']),n['selector'])
 # Every plotted scalar is a literal source selection. There is no curve fit.
 fm=read('figures/FIGURE_MANIFEST.json');fd=read('figures/FIGURE_DATA.json')
 for src,h in fm['inputs'].items():ck(sha(root/src)==h,'figure input hash mismatch: '+src)
 for f in fm['outputs']:ck(sha(root/'figures'/f['path'])==f['sha256'],'figure output hash mismatch: '+f['path'])
 ck(sha(root/'render_figures.py')==fm['renderer_sha256'],'figure renderer hash mismatch');ck(sha(root/'figures/FIGURE_DATA.json')==fm['data_sha256'],'figure data hash mismatch')
 for n in fd['numbers']:
  ck(pointer(read(n['source'],True),n['selector'])==n['original_literal'],'plotted literal mismatch: '+n['source']+n['selector'])
 ck(registry['figure_numbers']==fd['numbers'],'main registry does not incorporate current figure selections')
 ck(registry.get('figure_reference_curves',[])==fd.get('reference_curves',[]),'main registry does not incorporate analytic display curves')
 for path,h in fm.get('renderer_dependencies',{}).items():ck(sha(root/path)==h,'figure renderer dependency hash mismatch: '+path)
 schematic=fm.get('schematics',{})
 if schematic:
  ck(sha(root/schematic['renderer'])==schematic['renderer_sha256'],'schematic renderer hash mismatch')
  ck(sha(root/schematic['input_spec'])==schematic['input_sha256'],'schematic layout hash mismatch')
  schematic_paths={r['path'] for r in schematic.get('outputs',[])}
  ck(schematic_paths=={'model_dependencies.pdf'},'Model-dependency schematic inventory differs')
  for row in schematic.get('outputs',[]):
   ck(sha(root/'figures'/row['path'])==row['sha256'],'schematic output hash mismatch: '+row['path'])
   ck(any(f['path']==row['path'] and f['sha256']==row['sha256'] for f in fm['outputs']),'schematic missing from main figure manifest: '+row['path'])
 else:ck(False,'Pass 4 schematic provenance is missing')
 ofm=read('figures/OPTION_B_FIGURE_MANIFEST.json');ofd=read('figures/OPTION_B_FIGURE_DATA.json')
 ck(ofm['renderer_sha256']==sha(root/'render_option_b_figures.py'),'Pass 4 optical renderer hash mismatch')
 ck(ofm['data_file']=='OPTION_B_FIGURE_DATA.json' and ofm['data_sha256']==sha(root/'figures/OPTION_B_FIGURE_DATA.json'),'Pass 4 optical figure data hash mismatch')
 for path,h in ofm['inputs'].items():ck(sha(root/path)==h,'Pass 4 optical figure input changed: '+path)
 for row in ofm['outputs']:
  ck(sha(root/'figures'/row['path'])==row['sha256'],'Pass 4 optical figure output changed: '+row['path'])
  ck(any(f['path']==row['path'] and f['sha256']==row['sha256'] for f in fm['outputs']),'optical output absent from main manifest: '+row['path'])
 for item in ofd['numbers']:
  ck(pointer(read(item['source'],True),item['selector'])==item['original_literal'],'Pass 4 plotted literal differs: '+item['source']+item['selector'])
  ck(item in fd['numbers'],'Pass 4 plotted selection absent from main figure data')
 # This is declared scalar display arithmetic, never an eigenproblem or fit.
 import numpy as np
 for item in ofd.get('derived_display_values',[]):
  ck(item['transform']=='hypot(real,imag)','undeclared optical profile display transform')
  obj=read(item['source'],True)
  expected=repr(float(np.hypot(float(pointer(obj,item['real_selector'])),float(pointer(obj,item['imag_selector'])))))
  ck(expected==item['plotted_literal'],'optical profile display arithmetic differs')
 for item in ofd.get('annotations',[]):
  ck(pointer(read(item['source']),item['selector'])==item['empty_sampled_band'],'optical critical-band annotation differs')
 report['pass4_optical_display_values']=len(ofd.get('derived_display_values',[]))
 report['plotted_selections']=len(fd['numbers']);report['vector_figures']=len(fm['outputs'])
 cmap=read('CLAIM_EVIDENCE.json');selector_count=0
 for c in cmap['claims']:
  for e in c['evidence']:pointer(read(e['path']),e['selector']);selector_count+=1
  for s in c['producing_sources']+c['configurations']:ck((root/s).is_file(),'claim dependency missing: '+s)
  for r in c['reports']:ck((root/r['path']).is_file(),'claim report missing: '+r['path'])
 report.update(claim_groups=len(cmap['claims']),claim_selectors=selector_count)
 audit=read('evidence/research/pde_ledger_v3/_measurements/cross_sector_dimensional_audit.json');dc=[r for r in audit['rows'] if r['test']=='dimension_check']
 counts={'total':len(dc),'compatible':sum(r['compatible'] for r in dc),'incompatible':sum(not r['compatible'] for r in dc)};report['dimensional_record_counts']=counts
 ck(counts=={'total':101,'compatible':98,'incompatible':3},'manuscript audit count does not describe saved inventory')
 dyn=read('evidence/research/pde_ledger_v3/_measurements/charge_light_stage2_dynamics.json');em=[r['name'] for r in dyn['runs'] if r['name'].startswith('em_')];report['em_run_names']=em
 ck(set(em)=={'em_e1','em_e2','em_e3_parallel','em_e3_antiparallel','em_e3_turnon','em_e4_grid','em_e4_dt'},'seven-run inventory mismatch')
 sharp=read('evidence/research/pde_ledger_v3/_measurements/charge_light_stage2_sharp_summary.json');report['sharp_run_names']=[r['name'] for r in sharp['rows'] if r['test']=='sharp_run'];ck(len(report['sharp_run_names'])==5,'five sharp-run inventory mismatch')
 review=(root/'REVIEW_STATUS.md').read_text();quote=re.search(r'^> (.+)$',review,re.M).group(1)
 ck(quote in (root/'evidence/software/stage1_solver/reports/charge_light_stage2_dynamics.md').read_text(),'literal review scope differs from baseline')
 ck((root/'scripts/s11c_guarded_run.py').read_bytes()==(root/'evidence/scripts/s11c_guarded_run.py').read_bytes(),'guard copy differs')
 b1=read('calculations/b1_results.json')
 ck(b1['source_sha256']==sha(root/'calculations/b1_saved_data.py'),'B1 reducer changed after result')
 ck(b1['config_sha256']==sha(root/'calculations/b1_config.json'),'B1 config changed after result')
 for name,h in b1['inputs_sha256'].items():ck(sha(root/name)==h,'B1 frozen input changed: '+name)
 report['B1_frozen_inputs']=list(b1['inputs_sha256'])
 report['paired_author_symbolic_layers']=[]
 for base,declared in [('calculations/',116),('calculations/option_b/pass4/analytics/',40),('calculations/option_b/pass5/analytics/',27),('calculations/option_b/pass6/analytics/',31)]:
  cas=read(base+'verification_summary.json')
  ck(cas['input_sha256']==sha(root/(base+'verification_config.json')),'CAS config changed: '+base)
  for name,h in cas['sources'].items():
   source=base+name if '/' not in name else name
   ck(sha(root/source)==h,'CAS source changed: '+source)
  ck(len(cas['checks'])==declared,'CAS layer count changed: '+base)
  ck(len({c['name'] for c in cas['checks']})==declared,'duplicate CAS summary identity: '+base)
  for engine in ['sympy','wolfram']:
   result=read(base+engine+'_results.json')
   ck(result['all_algebraic_identities_hold'],'unresolved algebra in '+base+engine)
   ck(result['config']==read(base+'verification_config.json'),'CAS result config differs: '+base+engine)
   suffix='py' if engine=='sympy' else 'wl'
   ck(result['source_sha256']==sha(root/(base+'verify_'+engine+'.'+suffix)),'CAS engine source hash mismatch: '+base+engine)
   ck(len(result['rows'])==declared and {r['name'] for r in result['rows']}=={r['name'] for r in cas['checks']},'CAS coverage mismatch: '+base+engine)
   ck(all(r['identity_holds'] and r['residual']=='0' for r in result['rows']),'nonzero or conditional symbolic residual: '+base+engine)
  ck(not cas['unresolved'] and all(c['both_symbolic_identities_hold'] for c in cas['checks']),'paired CAS unresolved: '+base)
  report['paired_author_symbolic_layers'].append({'source':base+'verification_summary.json','checks':len(cas['checks']),'scope':'author-written algebra verification; not independent scientific review'})
 report['paired_author_symbolic_identities']=116
 report['pass4_paired_author_symbolic_identities']=40
 report['pass5_paired_author_symbolic_identities']=27
 report['pass6_paired_author_symbolic_identities']=31
 # Post-baseline results remain separate from the immutable evidence snapshot.
 supplement=read('OPTION_B_MANIFEST.json');supplement_files=[]
 for f in supplement['files']:
  path=root/f['path'];ck(path.resolve().is_relative_to(root),'supplement path escapes package: '+f['path'])
  ck(path.is_file() and not path.is_symlink(),'missing/symlink supplement file: '+f['path'])
  if path.is_file():ck(sha(path)==f['sha256'],'supplement hash mismatch: '+f['path'])
  if 'bytes' in f and path.is_file():ck(path.stat().st_size==f['bytes'],'supplement length mismatch: '+f['path'])
  supplement_files.append(f['path'])
 ck(len(supplement_files)==len(set(supplement_files)),'duplicate supplement file')
 report['supplement_manifest_schema']=supplement.get('schema')
 report['supplement_files']=len(supplement_files)
 report['supplement_review_status']=supplement.get('status')
 for key in ['missing_files','incomplete_controls','unmatched_recorded_hashes','pending_author_controls']:ck(not supplement.get(key),'supplement '+key)
 report['pending_author_controls']=supplement.get('pending_author_controls',[])
 report['author_dispositions']=supplement.get('author_dispositions',[])
 report['supplement_controls']=[{'id':c['id'],'numerical_status':c.get('numerical_status',c['status']),'process_status':c.get('process_status'),'review_status':c['review_status']} for c in supplement['controls']]
 ck(all(c['status']=='completed' for c in supplement['controls']),'incomplete declared supplement control')
 ck(supplement['baseline_commit']==manifest['baseline_commit'],'supplement refers to different baseline')
 ck(supplement.get('symbolic_layers')==[{'control':'paired-CAS','declared_checks':116},{'control':'P4-paired-CAS','declared_checks':40},{'control':'P5-paired-CAS','declared_checks':27},{'control':'P6-paired-CAS','declared_checks':31}],'symbolic supplement layers changed')
 available=set(supplement_files)|{'evidence/'+f['path'] for f in manifest['files']}
 for f in supplement['files']:
  for field in ['producing_sources','configurations','input_paths']:
   ck(set(f.get(field,[]))<=available,'supplement dependency closure incomplete: '+f['path']+':'+field)
 from pack_release import load_option_manifest
 try:load_option_manifest(root)
 except (ValueError,KeyError,OSError) as exc:ck(False,'release inventory: '+str(exc))
 from rebuild_saved_package import reduction_commands
 try:report['stored_output_reproduction_commands']=reduction_commands(root)
 except (ValueError,KeyError,OSError) as exc:ck(False,'saved-only executable whitelist: '+str(exc))
 ck(registry['supplement_manifest']['sha256']==sha(root/'OPTION_B_MANIFEST.json'),'number registry supplement pin mismatch')
 # Pass 6 provenance checks do not assert any desired physical outcome.
 p6state=read('calculations/option_b/pass6/monopole/closed_loop_velocity.json')
 p4state=read('calculations/option_b/pass4/attachment/B_closed_loop_results.json')['provenance']['final_state_record']
 ck(p6state['source_state_sha256']==p4state['sha256'],'closed-loop velocity export has a different archival state checksum')
 ck(len(p6state['edge_and_corner_velocity'])==15*p6state['side']**3,'closed-loop velocity export shape differs')
 p6rest=read('calculations/option_b/pass6/monopole/rest_offset_results.json')
 ck(p6rest['config']==read('evidence/research/pde_ledger_v3/_measurements/charge_light_stage2_monopole.json')['config'],'instrumented rest-offset preparation differs from frozen config')
 p6compare=next(r for r in p6rest['pass6_diagnostics'] if r['test']=='baseline_comparison')
 report['pass6_diagnostics']={'rest_offset_baseline_rows':p6compare['baseline_rows'],'maximum_baseline_discrepancy':p6compare['maximum_absolute_discrepancy'],'preserved_state_export_checksum_matches':p6state['source_state_sha256']==p4state['sha256'],'pole_cases':len(read('calculations/option_b/pass6/optics/pole_results.json')['cases']),'scope':'Raw observations only, not target-answer assertions or independent review.'}
 forbidden=['Claude Opus','orchestrator verification','waived by the user','the review records','reviewed closeout','The review explicitly limits','No new Paper~3 calculation','author-inspection release candidate','CLAIM\\_EVIDENCE','NUMBER\\_PROVENANCE']
 ck(not any(w in tex for w in forbidden),'internal prose or obsolete crossing terminology remains')
 archaeology=re.findall(r'\b(?:saved|retained|earlier|original|old|certified|emitted literals)\b',re.sub(r'(?m)%.*$','',tex),re.I)
 report['project_history_terms']=archaeology;ck(not archaeology,'project-history terminology remains in manuscript')
 ck(not re.search(r'(?<![\w.])\.\d',tex),'decimal without leading zero')
 ck(not re.search(r'[0-9a-f]{40}',tex),'raw checkpoint in manuscript')
 bib=(root/'references.bib').read_text();keys=set(re.findall(r'@\w+\{([^,]+)',bib));cites=set(k for group in re.findall(r'\\cite\{([^}]+)\}',tex) for k in group.split(','));ck(cites<=keys,'missing bibliography key');report['bibliography_entries']=len(keys)
 ck(not any(w in bib for w in ['sciencemadness.org','wikisource.org','neo-classical-physics.info','.php']),'verification mirror retained as bibliography URL')
 labels=re.findall(r'\\label\{([^}]+)\}',tex);references=re.findall(r'\\(?:ref|eqref)\{([^}]+)\}',tex)
 ck(len(labels)==len(set(labels)),'duplicate TeX label')
 ck(set(references)<=set(labels),'undefined source reference label')
 float_labels=[x for x in labels if x.startswith(('fig:','tab:'))]
 report['unreferenced_floats']=sorted(set(float_labels)-set(references))
 ck(not report['unreferenced_floats'],'unreferenced figure/table')
 report['figure_count']=len([x for x in float_labels if x.startswith('fig:')]);report['table_count']=len([x for x in float_labels if x.startswith('tab:')])
 ck('OPTION_B_' not in tex,'unfinished manuscript result placeholder')
 log=(root/'build/manuscript.log').read_text();issues=re.findall(r'^.*(?:^!|Overfull \\hbox|LaTeX Warning: (?:Citation|Reference)|There were undefined references|Missing character).*$' ,log,re.M);report['typesetting_issues']=issues;ck(not issues,'unresolved typesetting diagnostics')
 info=subprocess.run(['pdfinfo',str(root/'manuscript.pdf')],check=True,capture_output=True,text=True).stdout
 report['pdf_pages']=int(re.search(r'^Pages:\s+(\d+)',info,re.M).group(1));report['pdf_sha256']=sha(root/'manuscript.pdf')
 subprocess.run(['pdftotext','-layout',str(root/'manuscript.pdf'),str(out/'manuscript-extracted.txt')],check=True)
 report['files_checked_are_local']=True
 for path,contents in _BYTE_CACHE.items():ck(path.read_bytes()==contents,'validation input changed during run: '+str(path.relative_to(root)))
 report['input_snapshots_rechecked']=len(_BYTE_CACHE)
 report['errors']=errors
 # Emit all inventory information before declaring mechanical validity.
 (out/'validation_results.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report),flush=True)
 status={'mechanical_integrity':'pass' if not errors else 'fail','scientific_review':'not performed','scope':report['scope'],'errors':errors}
 (out/'validation_status.json').write_text(json.dumps(status,indent=2)+'\n')
 return 0 if not errors else 1
if __name__=='__main__':sys.exit(main())
