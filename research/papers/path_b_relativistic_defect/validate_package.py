#!/usr/bin/env python3
"""Mechanical publication validation; does not relabel the scientific scope."""
from common import *
from decimal import Decimal
from collections import Counter
from calculations.wolfram_diagnostics import inspect_kernel,detection_controls
def main():
 root,out=cli();guarded();out.mkdir(parents=True,exist_ok=True);checks=[]
 def ck(id,ok,detail=''):checks.append({'id':id,'ok':bool(ok),'detail':detail})
 sources=read(root/'SOURCE_MANIFEST.json');ck('immutable-baseline',sources['baseline_commit']==BASE)
 for row in sources['files']:
  p=root/'evidence'/row['path'];ck('source:'+row['path'],p.is_file() and not p.is_symlink() and sha(p)==row['sha256']);ck('readonly:'+row['path'],p.stat().st_mode&0o222==0)
 ck('no-annex-chunks-in-snapshot',not any('/fields/' in row['path'] and row['path'].endswith('.json.gz') for row in sources['files']))
 ck('no-preregistration-snapshot',not any('preregistration' in row['path'] for row in sources['files']))
 ck('no-historical-producer-snapshot',not any(re.search(r'/path_b_b[123]_.*\.py$',row['path']) for row in sources['files']))
 old=root/'evidence/research/papers/microscopic_brane_spin2/PARAMETER_LEDGER.json';ledger=read(root/'PARAMETER_LEDGER.json');raw=old.read_text();start=raw.index('[',raw.index('"rows"'));oldrows,end=json.JSONDecoder().raw_decode(raw[start:]);lex=raw[start+1:start+end-1].rstrip()
 ck('ledger-schema3',ledger['schema_version']==3);ck('ledger-inherited-54',len(oldrows)==54 and ledger['rows'][:54]==oldrows);ck('ledger-inherited-row-bytes',lex in (root/'PARAMETER_LEDGER.json').read_text());ck('ledger-source-hash',ledger['inherited_source_sha256']==sha(old));ck('ledger-class-scope',ledger['class_scope']==read(old)['class_scope'])
 for id in ['P5-Path-A-form-factor','P5-Path-A-vacuum','P5-R4','P5-R3','P5-draining-mouth','P5-longtime-Love']:ck('open:'+id,any(r['id']==id and r['class']=='open_obligation' for r in ledger['rows']))
 ck('unique-ledger-ids',len({r['id'] for r in ledger['rows']})==len(ledger['rows']))
 tex='\n'.join((root/p).read_text() for p in ['manuscript.tex','appendices.tex']);nums=read(root/'NUMBER_PROVENANCE.json')['numbers'];used=re.findall(r'\\N\{([^}]+)\}',tex);ck('number-macros-resolve',set(used)<=set(nums),sorted(set(used)-set(nums)))
 cache={}
 for key,row in nums.items():
  source=row['source']
  if source not in cache:cache[source]=read(root/source)
  value=pointer(cache[source],row['pointer']);op=row.get('operation')
  if op and op['kind']=='count_matching':value=sum(all(r[k]==v for k,v in op['where'].items()) for r in value)
  if op and op['kind']=='max_abs_sources':
   selection=pointer(read(root/op['selection_source']),op['selection_pointer']);expected_operands=[{'state':r['state_id'],'source':MEAS+r['source']['path'].split('_measurements/',1)[1],'pointer':f"/rows/{r['source']['row']}/virial_relative"} for r in selection]
   ck('number-maximum-selection:'+key,len(op['operands'])==6 and sha(root/op['selection_source'])==op['selection_sha256'] and [{k:r[k] for k in ['state','source','pointer']} for r in op['operands']]==expected_operands)
   for r in op['operands']:ck('number-maximum-operand:'+r['state'],sha(root/r['source'])==r['source_sha256'] and str(pointer(read(root/r['source']),r['pointer']))==r['full_literal'])
   value=max(abs(Decimal(str(pointer(read(root/r['source']),r['pointer'])))) for r in op['operands'])
  if op and op['kind']=='relative_percent':
   ref=read(root/op['reference_source']);ck('number-reference:'+key,sha(root/op['reference_source'])==op['reference_sha256']);value=(Decimal(str(value))/Decimal(str(pointer(ref,op['reference_pointer'])))-1)*100
  ck('number-source:'+key,sha(root/source)==row['source_sha256'] and str(value)==row['full_literal'])
  form=format(Decimal(row['full_literal'])*Decimal(row['scale']),row['format'])
  if 'e' in form.lower():m,e=form.lower().split('e');form=m+r'\times10^{'+str(int(e))+'}'
  ck('number-rounding:'+key,form==row['display_tex'])
 for record in read(root/'NUMBER_PROVENANCE.json')['prose_measurements']:
  lines=(root/record['source']).read_text().splitlines();ck('prose-number:'+record['query'],sha(root/record['source'])==record['source_sha256'] and all(lines[m['line']-1]==m['verbatim'] for m in record['matches']))
 for state in read(root/'calculations/verification_inputs.json')['saved_states']:
  source=read(root/state['source']);row=pointer(source,state['pointer']);ck('saved-input:'+state['state'],sha(root/state['source'])==state['source_sha256'] and all(str(row[k])==v for k,v in state['values'].items()))
 banned=['SCOPED CLEAR','Claude','Opus','AI-assisted','REVISE','_scratch/','bd6919ee'];ck('scientific-prose-only',not any(t in tex for t in banned))
 ck('scope-G-supplied','supplied' in tex and 'draining mouths' in tex and 'non-discriminating' in tex)
 ck('endpoint-correction-visible',r'2S-\frac1S' in tex and 'large $S$' in tex)
 summary=read(root/'calculations/results/verification_summary.json');ck('paired-suite',not summary['unresolved'] and all(r['ok'] for r in summary['checks']));ck('paired-unique-IDs',len({r['id'] for r in summary['checks']})==summary['counts']['total']==157);ck('ten-dimensional-closures',sum(r['category']=='dimensional' for r in summary['checks'])==10);ck('disjoint-counts',summary['counts']=={'total':157,'positive':137,'structural':10,'negative':10});ck('ten-physical-controls',summary['counts']['negative']==10);ck('ten-protocol-controls',len(summary['protocol_controls'])==10 and all(r['rejected'] for r in summary['protocol_controls']));ck('six-quadrature-closed-form-comparisons',len(summary['closed_form_comparisons'])==6 and all(r['ok'] for r in summary['closed_form_comparisons']))
 disposition=next((r for r in ledger['rows'] if r['id']=='P5-Path-B-disposition'),None);ck('Path-B-inherited-obligation-disposition',disposition and all(x in str(disposition) for x in ['P4-Path-B-defect','P4-probe-rim','P4','Ordinary Maxwell','throat geometry','non-discriminating','R3','ell>=1','s_cov=-1/2']))
 ids={r['id'] for r in summary['checks']}
 audit=read(root/'calculations/results/WOLFRAM_DIAGNOSTICS.json');ck('Wolfram-diagnostic-source',audit['helper_sha256']==sha(root/'calculations/wolfram_diagnostics.py'));ck('Wolfram-detection-controls',audit['controls']==detection_controls() and all(x['rejected'] for x in audit['controls']))
 expected_wolfram={Path(r['script']).name for r in read(root/'calculations/results/VERIFICATION_RUNS.json')['runs'] if r['script'].endswith('.wl')};ck('six-Wolfram-stream-pairs',len(audit['runs'])==6 and {r['script'] for r in audit['runs']}==expected_wolfram)
 for r in audit['runs']:
  result=root/'calculations/results'/(Path(r['script']).stem+'.json');observed=inspect_kernel(r['script'],r['streams']['stdout']['text'],r['streams']['stderr']['text'],read(result).get('objects',{}));ok=observed['passed'] and all(r[k]==v for k,v in observed.items()) and r['script_sha256']==sha(root/'calculations'/r['script']) and r['result_sha256']==sha(result);ck('Wolfram-streams-and-operands:'+r['script'],ok)
  if not ok:
   write(out/'VALIDATION.json',{'baseline':BASE,'checks':checks,'failures':[x for x in checks if not x['ok']]});raise RuntimeError('Unexpected Wolfram message, missing operand or changed diagnostics: '+r['script'])
 for r in read(root/'calculations/results/VERIFICATION_RUNS.json')['runs']:
  ck('engine-source:'+r['script'],sha(root/r['script'])==r['script_sha256'] and sha(root/'common.py')==r['common_sha256']);ck('engine-result:'+r['script'],sha(root/'calculations/results'/r['result'])==r['result_sha256']);g=r['guard'];ck('engine-guard:'+r['script'],g['memory_max_bytes']==2147483648 and g['memory_swap_max_bytes']==0 and g['tasks_max']==64 and g['limits_verified'] and g['peak_sampled_bytes']<=2147483648 and g['kernel_cgroup_HWM_bytes']<=2147483648 and g['duration_validation']['actual']['RuntimeMaxUSec']=='infinity')
 eqs=read(root/'EQUATIONS.json')['equations'];labels=re.findall(r'\\label\{(eq:[^}]+)\}',tex);ck('all-displays-catalogued',set(labels)=={r['id'] for r in eqs} and len(labels)==len(eqs))
 categories={r['id']:r['category'] for r in summary['checks']}
 for r in eqs:ck('equation:'+r['id'],sha(root/r['source'])==r['source_sha256'] and set(r['paired_check_ids']+r['dimensional_check_ids']+r['structural_check_ids'])<=ids and all(categories[x] not in ['structural','mutation','dimensional'] for x in r['paired_check_ids']) and all(categories[x]=='structural' for x in r['structural_check_ids']) and all(categories[x]=='dimensional' for x in r['dimensional_check_ids']) and bool(r['dimensions']) and isinstance(r['evidence_only_parts'],list))
 byeq={r['id']:r for r in eqs}
 for name,required in {'eq:boundaryforce':{'boundary-force'},'eq:gravity':{'Einstein-mass'},'eq:gravitysources':{'gravity-epsilon','gravity-pressure'},'eq:curvedradial':{'Einstein-lapse','curved-EL-u','curved-EL-plus','curved-EL-minus','curved-EL-a'},'eq:Shapiro':{'endpoint-impact-exact'}}.items():ck('substantive-coverage:'+name,required<=set(byeq[name]['paired_check_ids']))
 ck('curved-first-law-evidence-only',any('first law' in x for x in byeq['eq:tails']['evidence_only_parts']))
 claims=read(root/'CLAIM_EVIDENCE.json');ck('all-equations-traced-with-limits',set(labels)<=set(x for c in claims['claims'] for x in c['equations']) and claims['verification_counts']==summary['counts']);ck('catalog-counts',read(root/'EQUATIONS.json')['verification_counts']==summary['counts'])
 for c in claims['claims']:
  ck('claim-qualified:'+c['id'],bool(c['qualification']))
  for r in c['evidence']:ck('claim-source:'+c['id']+r['path'],sha(root/r['path'])==r['sha256'])
 fig=read(root/'figures/FIGURE_MANIFEST.json');ck('eight-vector-figures',len(fig['figures'])==8);ck('figure-renderer',fig['renderer_sha256']==sha(root/'render_figures.py'))
 for row in fig['figures']:
  ck('figure:'+row['name'],sha(root/'figures'/(row['name']+'.pdf'))==row['sha256'])
  for r in row['sources']:ck('figure-data:'+row['name']+r['pointer'],r['path'].startswith('evidence/') and sha(root/r['path'])==r['sha256'])
 cites={x.strip() for s in re.findall(r'\\cite\{([^}]+)\}',tex) for x in s.split(',')};bib=set(re.findall(r'@\w+\{([^,]+),',(root/'references.bib').read_text()));lit=read(root/'LITERATURE_VERIFICATION.json');ck('citations-verified',cites<=bib and cites<={r['id'] for r in lit['records']});ck('no-observational-fit-inputs',read(root/'OBSERVATIONAL_INPUTS.json')['fit_inputs']==[])
 build=read(root/'build/BUILD_RESULT.json');ck('current-PDF',sha(root/'manuscript.pdf')==build['pdf_sha256']);ck('clean-LaTeX',not build['warnings'] and not build['bibtex_warnings'],build['warnings']+build['bibtex_warnings'])
 if (root/'VISUAL_REVIEW.json').exists():
  v=read(root/'VISUAL_REVIEW.json');ck('visual-PDF-current',v['pdf_sha256']==sha(root/'manuscript.pdf'));ck('all-pages-viewed',[p['page'] for p in v['pages'] if p['reviewed']]==list(range(1,build['pages']+1)));ck('all-figures-viewed',len(v['figures'])==8 and all(r['reviewed'] and sha(root/r['path'])==r['sha256'] for r in v['figures']))
 else:ck('visual-review-present',False)
 result={'baseline':BASE,'counts':{'checks':len(checks),'passed':sum(r['ok'] for r in checks),'pages':build['pages'],'figures':len(fig['figures']),'snapshot_files':len(sources['files']),'ledger_rows':len(ledger['rows']),'equations':len(eqs),'numeric_macros':len(nums)},'checks':checks,'failures':[r for r in checks if not r['ok']]};write(out/'VALIDATION.json',result)
 if result['failures']:raise SystemExit(1)
if __name__=='__main__':main()
