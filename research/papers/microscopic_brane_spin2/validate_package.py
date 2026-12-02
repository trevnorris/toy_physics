#!/usr/bin/env python3
"""Validate immutable provenance, paired results, editorial scope and final layout log."""
from common import *
import re,collections

def main():
 root,out=cli();guarded();out.mkdir(parents=True,exist_ok=True);checks=[]
 def ck(id,ok,detail=''):checks.append({'id':id,'ok':bool(ok),'detail':detail})
 manifest=read(root/'SOURCE_MANIFEST.json');ck('baseline-pin',manifest['baseline_commit']==BASE)
 for r in manifest['files']:
  path=root/'evidence'/r['path'];ck('snapshot:'+r['path'],path.is_file() and sha(path)==r['sha256'])
 old=root/'evidence/research/papers/relativistic_1pn_obstructions/PARAMETER_LEDGER.json';ledger=read(root/'PARAMETER_LEDGER.json');orig=read(old)['rows'];ck('ledger-v2',ledger['schema_version']==2);ck('inherited-rows',ledger['rows'][:34]==orig and len(orig)==34)
 # Check lexical row object preservation, not merely parsed equality.
 raw=old.read_text();start=raw.index('[',raw.index('"rows"'));array,end=json.JSONDecoder().raw_decode(raw[start:]);original=raw[start+1:start+end-1].rstrip();newraw=(root/'PARAMETER_LEDGER.json').read_text();ck('inherited-row-bytes',original in newraw)
 ck('new-ledger-fields',all(all(k in r and r[k] for k in ['id','premise','consequence','independent_test','calibrated_to','out_of_sample']) for r in ledger['rows']));ck('new-ledger-ids',all(r['id'].startswith('P4-') for r in ledger['rows'][34:]))
 ck('class-scope-inherited',ledger['class_scope']==read(old)['class_scope'])
 ck('open-obligations',all(any(r['id']==id and r['class']=='p4_obligation' for r in ledger['rows'][34:]) for id in ['P4-Path-A-form-factor','P4-Path-A-vacuum','P4-Path-B-defect']))
 ck('exclusion-vocabulary',all(r['class']=='exclusion' for r in ledger['rows'][34:] if r['id'] in ['P4-A1','P4-A2','P4-B-PV','P4-B-metric','P4-C1','P4-C2','P4-D-force','P4-D-loop','P4-E1-vacuum','P4-E2-q']))
 nums=read(root/'NUMBER_PROVENANCE.json')['numbers'];tex='\n'.join((root/f).read_text() for f in ['manuscript.tex','appendices.tex']);used=re.findall(r'\\N\{([^}]+)\}',tex)
 ck('numeric-macros-resolve',set(used)<=set(nums),sorted(set(used)-set(nums)))
 from decimal import Decimal
 for key,r in nums.items():
  ck('numeric-source:'+key,sha(root/r['source'])==r['source_sha256'] and str(pointer(read(root/r['source']),r['pointer']))==r['full_literal'])
  formatted=format(Decimal(r['full_literal'])*Decimal(r['scale']),r['format'])
  if 'e' in formatted.lower():mant,ex=formatted.lower().split('e');formatted=mant+r'\times10^{'+str(int(ex))+'}'
  ck('numeric-rounding:'+key,formatted==r['display_tex'])
 ck('standard-alpha2',nums['alpha2-solar']['full_literal']=='2.4e-7' or Decimal(nums['alpha2-solar']['full_literal'])==Decimal('2.4e-7'))
 ck('no-hardtyped-measured-decimals',not re.search(r'(?<![A-Za-z])\d+\.\d+|\\times\s*10\^\{-\d+\}',re.sub(r'\\title\{.*?\\begin\{document\}','',tex,flags=re.S).split(r'\begin{abstract}',1)[-1]),'Measured decimals/exponents must use numeric macros; bibliography identifiers and formatting excluded.')
 banned=[r'Round [12]',r'N[1-8][–-]N[1-8]',r'GPT',r'Claude',r'Opus',r'SCOPED CLEAR',r'REVISE',r'_scratch/',r'AI-assisted',r'185ad1a7',r'54b09766']
 ck('scientific-prose-only',not any(re.search(p,tex) for p in banned))
 summary=read(root/'calculations/results/verification_summary.json');ck('paired-suite-passed',not summary['unresolved'] and all(r['ok'] for r in summary['checks']));ids={r['id'] for r in summary['checks']};ck('check-counts',dict(collections.Counter(r['category'] for r in summary['checks']))==summary['all_counts'] and len(ids)==summary['total']);ck('negative-controls',summary['negative_controls']==sum(r['negative_control'] for r in summary['checks']))
 positive=[r for r in summary['checks'] if not r['negative_control'] and r['category']!='structural']
 ck('disjoint-verification-counts',dict(collections.Counter(r['category'] for r in positive))==summary['counts'] and len(positive)==summary['falsifiable_positive_checks'] and summary['falsifiable_positive_checks']+summary['structural_checks']+summary['negative_controls']==summary['total'])
 ck('physical-input-controls',all('mutated_dimensions' in r and r['mutated_dimensions']!=r['original_dimensions'] for r in summary['checks'] if r['negative_control'] and r['category']=='dimensional'))
 ck('comparator-controls',len(summary['protocol_controls'])==12 and all(r['rejected'] for r in summary['protocol_controls']))
 for r in read(root/'calculations/results/VERIFICATION_RUNS.json')['runs']:
  ck('verified-source:'+r['script'],sha(root/r['script'])==r['script_sha256'] and sha(root/r['input'])==r['input_sha256'] and sha(root/'calculations/results'/r['result'])==r['result_sha256'])
  ck('verified-dependencies:'+r['script'],all(sha(root/name)==digest for name,digest in r['dependencies'].items()))
  g=r['guard'];ck('guard:'+r['script'],g['tasks_max']==64 and g['memory_max_bytes']==2147483648 and g['memory_swap_max_bytes']==0 and g['duration_validation']['actual']['RuntimeMaxUSec']=='infinity')
 eqs=read(root/'EQUATIONS.json')['equations'];labels=re.findall(r'\\label\{(eq:[^}]+)\}',tex);ck('all-displays-catalogued',set(labels)=={r['id'] for r in eqs} and len(labels)==len(eqs))
 for r in eqs:ck('equation:'+r['id'],len(r['paired_check_ids'])==len(set(r['paired_check_ids'])) and not set(r['paired_check_ids'])&set(r['dimensional_check_ids']) and set(r['paired_check_ids'])<=ids and bool(r['dimensions']) and sha(root/r['source'])==r['source_sha256'])
 fm=read(root/'figures/FIGURE_MANIFEST.json');ck('six-vector-figures',len(fm['figures'])==6);ck('figure-generator-pin',fm['renderer_sha256']==sha(root/'render_figures.py'))
 for r in fm['figures']:
  ck('figure:'+r['name'],sha(root/'figures'/(r['name']+'.pdf'))==r['sha256'])
  for s in r['sources']:ck('figure-source:'+r['name']+s['pointer'],s['path'].startswith('evidence/') and sha(root/s['path'])==s['sha256'])
 claims=read(root/'CLAIM_EVIDENCE.json');ck('claim-display-coverage',set(labels)<=set(i for c in claims['claims'] for i in c['equations']))
 for c in claims['claims']:
  for s in c['evidence']:ck('claim-source:'+c['id'],sha(root/s['path'])==s['sha256'])
 bib=(root/'references.bib').read_text();lit=read(root/'LITERATURE_VERIFICATION.json');bibids=set(re.findall(r'@\w+\{([^,]+),',bib));citeids=set(x.strip() for m in re.findall(r'\\cite\{([^}]+)\}',tex) for x in m.split(','));ck('literature-coverage',citeids<=bibids and citeids<={r['id'] for r in lit['records']})
 build=read(root/'build/BUILD_RESULT.json');ck('pdf-current',sha(root/'manuscript.pdf')==build['pdf_sha256']);ck('latex-clean',not build['warnings'],build['warnings'])
 visual_path=root/'validation/VISUAL_REVIEW.json'
 if visual_path.exists():
  v=read(visual_path);ck('visual-current',v['pdf_sha256']==sha(root/'manuscript.pdf') and [p['page'] for p in v['pages'] if p['reviewed']]==list(range(1,build['pages']+1)) and all(r['reviewed'] and sha(root/r['file'])==r['sha256'] for r in v['figures']))
 else:ck('visual-current',False,'Every page and all six figures must be inspected before release.')
 result={'baseline':BASE,'counts':{'checks':len(checks),'passed':sum(r['ok'] for r in checks),'pdf_pages':build['pages'],'snapshot_files':len(manifest['files']),'equations':len(eqs),'ledger_rows':len(ledger['rows']),'numeric_macros':len(nums),'paired':summary['counts']},'checks':checks,'failures':[r for r in checks if not r['ok']]};write(out/'VALIDATION.json',result);print(json.dumps({'counts':result['counts'],'failures':result['failures']}))
 if result['failures']:raise SystemExit(1)
if __name__=='__main__':main()
