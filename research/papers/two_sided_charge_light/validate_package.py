#!/usr/bin/env python3
"""Mechanical evidence, selector, formatting and build validation; no physics test.

Raw inventory and diagnostics are written before the final integrity verdict.
No agreement with a physical target is asserted. Run under the supplied guard.
"""
import argparse, hashlib, json, re, subprocess, sys
from decimal import Decimal
from pathlib import Path

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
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
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--input',type=Path,required=True);ap.add_argument('--output',type=Path,required=True);a=ap.parse_args();root=a.input.resolve();out=a.output.resolve();out.mkdir(parents=True,exist_ok=True)
 errors=[];report={'scope':'Mechanical packaging, source identity, selection and formatting only; not independent scientific review.'}
 def ck(ok,msg):
  if not ok:errors.append(msg)
 def read(p,literals=False):return json.loads((root/p).read_text(),**({'parse_float':str,'parse_int':str} if literals else {}))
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
 for n in registry['numbers']:
  ck(n['id'] not in ids,'duplicate number id: '+n['id']);ids.add(n['id'])
  value=pointer(read(n['source'],True),n['selector']);literal_count+=1
  ck(str(value)==n['original_literal'],'literal mismatch: '+n['id']);ck(sha(root/n['source'])==n['source_sha256'],'number source hash mismatch: '+n['id'])
  dv=Decimal(str(value))
  if n.get('transform')=='one_minus':dv=Decimal(1)-dv
  if n.get('transform')=='percent':dv=Decimal(100)*dv
  ck(format(dv,n['format'])==n['rounded_display'],'rounding mismatch: '+n['id'])
  ck(all(n.get(k) for k in ['units','preparation','statistic_window','kind','limitation']),'number metadata missing: '+n['id'])
 tex=(root/'manuscript.tex').read_text();used=re.findall(r'\\val\{([^}]+)\}',tex)
 report['inline_math_newline_violations']=inline_math_newlines(tex)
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
 cas=read('calculations/verification_summary.json')
 ck(cas['input_sha256']==sha(root/'calculations/verification_config.json'),'CAS config changed')
 for name,h in cas['sources'].items():ck(sha(root/name)==h,'CAS source changed: '+name)
 for engine in ['sympy','wolfram']:
  result=read('calculations/'+engine+'_results.json')
  ck(result['all_algebraic_identities_hold'],'unresolved algebra in '+engine)
  ck(result['config']==read('calculations/verification_config.json'),'CAS result config differs: '+engine)
  suffix='py' if engine=='sympy' else 'wl'
  ck(result['source_sha256']==sha(root/('calculations/verify_'+engine+'.'+suffix)),'CAS engine source hash mismatch')
  ck({r['name'] for r in result['rows']}=={r['name'] for r in cas['checks']},'CAS coverage mismatch')
  ck(all(r['identity_holds'] and r['residual']=='0' for r in result['rows']),'nonzero or conditional symbolic residual')
 ck(not cas['unresolved'] and all(c['both_symbolic_identities_hold'] for c in cas['checks']),'paired CAS unresolved')
 report['paired_author_symbolic_identities']=len(cas['checks'])
 forbidden=['resonance','resonant','Claude Opus','orchestrator verification','waived by the user','the review records','reviewed closeout','The review explicitly limits','No new Paper~3 calculation','author-inspection release candidate','CLAIM\\_EVIDENCE','NUMBER\\_PROVENANCE']
 ck(not any(w in tex for w in forbidden),'internal prose or obsolete crossing terminology remains')
 ck(not re.search(r'(?<![\w.])\.\d',tex),'decimal without leading zero')
 ck(not re.search(r'[0-9a-f]{40}',tex),'raw checkpoint in manuscript')
 bib=(root/'references.bib').read_text();keys=set(re.findall(r'@\w+\{([^,]+)',bib));cites=set(k for group in re.findall(r'\\cite\{([^}]+)\}',tex) for k in group.split(','));ck(cites<=keys,'missing bibliography key');report['bibliography_entries']=len(keys)
 ck(not any(w in bib for w in ['sciencemadness.org','wikisource.org','neo-classical-physics.info','.php']),'verification mirror retained as bibliography URL')
 log=(root/'build/manuscript.log').read_text();issues=re.findall(r'^.*(?:^!|Overfull \\hbox|LaTeX Warning: (?:Citation|Reference)|There were undefined references|Missing character).*$' ,log,re.M);report['typesetting_issues']=issues;ck(not issues,'unresolved typesetting diagnostics')
 info=subprocess.run(['pdfinfo',str(root/'manuscript.pdf')],check=True,capture_output=True,text=True).stdout
 report['pdf_pages']=int(re.search(r'^Pages:\s+(\d+)',info,re.M).group(1));report['pdf_sha256']=sha(root/'manuscript.pdf')
 subprocess.run(['pdftotext','-layout',str(root/'manuscript.pdf'),str(out/'manuscript-extracted.txt')],check=True)
 report['files_checked_are_local']=True
 report['errors']=errors
 # Emit all inventory information before declaring mechanical validity.
 (out/'validation_results.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report),flush=True)
 status={'mechanical_integrity':'pass' if not errors else 'fail','scientific_review':'not performed','scope':report['scope'],'errors':errors}
 (out/'validation_status.json').write_text(json.dumps(status,indent=2)+'\n')
 return 0 if not errors else 1
if __name__=='__main__':sys.exit(main())
