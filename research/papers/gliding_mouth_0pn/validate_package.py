"""Mechanical source, serialization/rounding, citation and typesetting checks.
No solver import, fitting, evolution or scientific review is performed.
"""
from pathlib import Path
from decimal import Decimal
import ast,hashlib,json,re,subprocess
P=Path(__file__).resolve().parent

def jsondocs(text):
 out=[]
 while text.strip():
  value,end=json.JSONDecoder().raw_decode(text.lstrip());out.append(value);text=text.lstrip()[end:]
 return out

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def retains(old,new):
 """Allow added diagnostic fields while preserving every earlier value."""
 if isinstance(old,dict):return isinstance(new,dict) and all(k in new and retains(v,new[k]) for k,v in old.items())
 if isinstance(old,list):return isinstance(new,list) and len(old)==len(new) and all(retains(a,b) for a,b in zip(old,new))
 return old==new
def main():
 manifest=json.loads((P/'SOURCE_MANIFEST.json').read_text())
 for r in manifest['files']:
  if sha(P/'evidence'/r['path'])!=r['sha256']:raise RuntimeError('Snapshot changed: '+r['path'])
 if (P/'scripts/s11c_guarded_run.py').read_bytes()!=(P/'evidence/scripts/s11c_guarded_run.py').read_bytes():raise RuntimeError('Guard changed')
 prov=json.loads((P/'figures/provenance.json').read_text())
 for r in prov['figures']:
  if sha(P/'figures'/r['file'])!=r['sha256']:raise RuntimeError('Figure changed')
 for r in prov['inputs']:
  if sha(P/r['path'])!=r['sha256']:raise RuntimeError('Figure input changed')
 if sha(P/prov['renderer'])!=prov['renderer_sha256']:raise RuntimeError('Renderer changed')
 ver=json.loads((P/'calculations/verification.json').read_text())
 for r in ver['runs']:
  if r['exit_code']!=0 or r['swap_max']!=0 or r['wall_deadline'] is not None or r['inactivity_deadline'] is not None:raise RuntimeError('Guard receipt failed')
  if sha(P/r['source'])!=r['source_sha256']:raise RuntimeError('Checked source changed')
 for r in ver['runs']:
  for inp in r.get('inputs',[]):
   if sha(P/inp['path'])!=inp['sha256']:raise RuntimeError('Checked input changed')
 for r in ver.get('superseded_runs',[]):
  if r['source'].startswith('calculations/history/') and sha(P/r['source'])!=r['source_sha256']:raise RuntimeError('Superseded source changed')
 # Parse actual algebra output; matching counts alone are insufficient.
 algebra={r['target']:r for r in ver['runs'] if r['target'].startswith('algebra-')}
 if set(algebra)!={'algebra-sympy','algebra-wolfram'}:raise RuntimeError('Missing algebra engine')
 pyrows=[json.loads(line) for line in algebra['algebra-sympy']['literal_stdout'].splitlines()]
 pysummary=pyrows[-1];pychecks=[r for r in pyrows if 'residual' in r]
 if any(r['residual']!='0' for r in pychecks):raise RuntimeError('Nonzero Python CAS residual')
 wlout=algebra['algebra-wolfram']['literal_stdout']
 wlsummary=json.loads(wlout.split('SUMMARY_JSON ',1)[1])
 wlchecks=re.findall(r'^([^|\n]+) \| computed .* \| comparison .* \| residual InputForm\[0\]$',wlout,re.M)
 checked_names=[r['name'] for r in pychecks]
 if checked_names!=wlchecks or len(checked_names)!=201 or len(set(checked_names))!=201:raise RuntimeError('CAS check inventories differ or are incomplete')
 for summary in (pysummary,wlsummary):
  if summary['check_names']!=checked_names or summary['equalities_checked']!=len(checked_names) or summary['new_trajectories']!=0:raise RuntimeError('CAS output summary mismatch')
 for r in algebra.values():
  if r['check_names']!=checked_names or r['equalities_checked']!=len(checked_names) or r['literal_stderr']:raise RuntimeError('CAS manifest mismatch')
  if r['memory_max']!=2*1024**3:raise RuntimeError('CAS cap mismatch')
 diagnostics=[line for line in wlout.splitlines() if '::' in line]
 allowed={'Limit::alimv: Warning: Assumptions that involve the limit variable are ignored.','General::stop: Further output of Limit::alimv will be suppressed during this calculation.'}
 if diagnostics!=algebra['algebra-wolfram']['diagnostics'] or any(line not in allowed for line in diagnostics):raise RuntimeError('Unrecorded Wolfram diagnostic')
 # Deterministic endpoint reduction is pinned to frozen inputs and literal stdout.
 collapse=[r for r in ver['runs'] if r['target']=='static-collapse']
 if len(collapse)!=1:raise RuntimeError('Missing collapse diagnostic')
 collapse=collapse[0]
 if sha(P/collapse['output'])!=collapse['output_sha256']:raise RuntimeError('Collapse result changed')
 cdata=json.loads((P/collapse['output']).read_text())
 if cdata!=jsondocs(collapse['literal_stdout'])[-1]:raise RuntimeError('Collapse output/receipt mismatch')
 if len(cdata['inputs'])!=6 or [r['L'] for r in cdata['rows']]!=[192,256,384]:raise RuntimeError('Collapse input inventory')
 if collapse['memory_max']!=2*1024**3 or collapse['literal_stderr']:raise RuntimeError('Collapse guard mismatch')
 for key in ['compactness_general_speeds','compactness_energy_identity','compactness_slow_carrier','compactness_slow_internal','carrier_inertia_fraction_rim_half']:
  if key not in checked_names:raise RuntimeError('Missing structural equality '+key)
 # New post-baseline PDE inputs/outputs remain distinct from immutable evidence.
 probe=json.loads((P/'calculations/single_mouth_probe.json').read_text())
 summaries=[r for r in ver['runs'] if r['target']=='single-mouth-summary']
 if len(summaries)!=1:raise RuntimeError('Missing signal reduction record')
 summary=summaries[0]
 if sha(P/summary['output'])!=summary['output_sha256'] or probe!=jsondocs(summary['literal_stdout'])[-1]:raise RuntimeError('Signal reduction output/receipt mismatch')
 if len(probe['results'])!=13:raise RuntimeError('Incomplete single-mouth controls')
 plateaus=[r for r in probe['results'] if 'background_accounted' in r]
 if [r['case'] for r in plateaus]!=['primary-0','box-0','grid-0']:raise RuntimeError('Incomplete background diagnostics')
 for r in plateaus:
  if r['window']!=[40,75] or not r['background_accounted']['rows']:raise RuntimeError('Background window changed or empty')
  if not r['speed_intake']['rows'] or 'intercept' not in r['speed_intake']:raise RuntimeError('Incomplete intake diagnostic')
 for inp in probe['inputs']:
  if sha(P/inp['path'])!=inp['sha256']:raise RuntimeError('Probe trajectory changed')
 drivers=[r for r in ver['runs'] if r['target'].startswith('single-mouth-probe:')]
 if len(drivers)!=13:raise RuntimeError('Missing guarded PDE execution record')
 for r in drivers:
  if sha(P/r['output'])!=r['output_sha256']:raise RuntimeError('PDE result changed')
  result=json.loads((P/r['output']).read_text())
  if result['source_sha256']!=r['source_sha256']:raise RuntimeError('PDE source mismatch')
  if result['config']['end']>=result['config']['L']:raise RuntimeError('Probe crosses image return')
 # Full-frequency refinement uses matching preparations and extraction windows.
 if [r['omega'] for r in probe['refinement']]!=[.3,.5,.7,1.]:raise RuntimeError('Incomplete frequency refinement')
 bycase={r['case']:r for r in probe['results']}
 for r in probe['refinement']:
  coarse=bycase[r['coarse_case']];fine=bycase[r['fine_case']]
  if coarse['window']!=fine['window'] or r['window']!=coarse['window']:raise RuntimeError('Mismatched extraction windows')
  for key in ['coarse_case','fine_case']:
   raw=json.loads((P/'calculations/single_mouth_runs'/(r[key]+'.json')).read_text())
   expected=.1 if key=='coarse_case' else .05
   if (raw['config']['L'],raw['config']['N'],raw['config']['dt'])!=(128,255,expected):raise RuntimeError('Refinement preparation mismatch')
  for key in ['harmonic_background_relative_shift','background_accounted_richardson_residual','background_scope']:
   if key not in r['reactive_mass']:raise RuntimeError('Incomplete harmonic background accounting')
 # Every earlier trajectory and every earlier reported response is preserved.
 oldprobe=json.loads((P/'calculations/history/pre_refinement/single_mouth_probe.json').read_text())
 if not retains(oldprobe['results'],probe['results'][:10]):raise RuntimeError('Prior response changed')
 oldprobe=json.loads((P/'calculations/history/pre_intake/single_mouth_probe.json').read_text())
 for key in ['results','refinement','inputs']:
  if not retains(oldprobe[key],probe[key]):raise RuntimeError('Pre-intake response or trajectory inventory changed')
 for key in ['intake_fixed_beta2','intake_contracted_exact','intake_relaxed_radius_beta2','intake_eccentric_monopole_derivative','intake_general_bound_mass_ratio','intake_held_binding_source_weight','probe_background_relative_reactive_mass']:
  if key not in checked_names:raise RuntimeError('Missing intake equality '+key)
 # The user-authorized handoff is separate from the immutable snapshot.
 handoff=json.loads((P/'calculations/static_box_provenance.json').read_text())
 original=handoff['original_source'];adapt=handoff['adaptation']
 if hashlib.sha256(original.encode()).hexdigest()!=handoff['original_source_sha256']:raise RuntimeError('Original handoff hash changed')
 if hashlib.sha256(handoff['original_stdout'].encode()).hexdigest()!=handoff['original_stdout_sha256']:raise RuntimeError('Original handoff stdout hash changed')
 if original.count(adapt['original_line'])!=1:raise RuntimeError('Ambiguous source adaptation')
 if original.replace(adapt['original_line'],adapt['replacement'])!=(P/handoff['adapted_source']).read_text():raise RuntimeError('Static algorithm changed beyond path relocation')
 if sha(P/handoff['adapted_source'])!=handoff['adapted_source_sha256']:raise RuntimeError('Adapted static source hash changed')
 for r in handoff['inputs']:
  if sha(P/r['path'])!=r['sha256']:raise RuntimeError('Static input changed')
 static=[r for r in ver['runs'] if r['target']=='static-box-bias']
 if len(static)!=1:raise RuntimeError('Expected one recorded static rerun')
 static=static[0];stdout=static['literal_stdout']
 if stdout!=handoff['original_stdout']:raise RuntimeError('Static stdout differs from handed-off output')
 pairs=re.findall(r'Fbox/Fopen indep=([0-9.]+) run=([0-9.]+)',stdout)
 if len(pairs)!=6 or any(a!=b for a,b in pairs):raise RuntimeError('Static printed force-ratio mismatch')
 if len(re.findall(r'^  d=',stdout,re.M))!=12:raise RuntimeError('Missing static extension rows')
 tex=(P/'manuscript.tex').read_text();bib=(P/'references.bib').read_text()
 # Pin every displayed derivation and require actual executed identities.
 coverage=json.loads((P/'calculations/DERIVATION_MAP.json').read_text())
 blocks=list(re.finditer(r'\\begin\{(equation\*?|align\*?)\}(.*?)\\end\{\1\}',tex,re.S))
 if len(blocks)!=len(coverage['display_blocks']):raise RuntimeError('Unmapped equation environment')
 for i,(m,row) in enumerate(zip(blocks,coverage['display_blocks']),1):
  if row['block']!=i or row['sha256']!=hashlib.sha256(m.group(0).encode()).hexdigest() or row['latex']!=m.group(2):raise RuntimeError('Derivation map stale')
  if row['kind'].startswith(('derived','conditional')) and not row['checks']:raise RuntimeError('Derived equation lacks CAS trace')
 for row in coverage['display_blocks']+coverage['inline_groups']:
  if any(name not in checked_names for name in row['checks']):raise RuntimeError('Unexecuted mapped equality')
 for row in coverage['baseline_cas']:
  if not (P/row['source']).is_file() or not (P/row['result']).is_file():raise RuntimeError('Missing historical CAS trace')
 for target,suffix in [('algebra-sympy','py'),('algebra-wolfram','wl')]:
  aux='calculations/derivation_steps.'+suffix
  if not any(x['path']==aux and x['sha256']==sha(P/aux) for x in algebra[target]['inputs']):raise RuntimeError('Auxiliary CAS source unpinned')
 # Compare benchmark exact rational strings to actual SymPy output, not a
 # duplicated implementation of the orbital formula. WL inventory also matches.
 pyreports={r['name']:r for r in pyrows if 'name' in r}
 for tag,benchmark in zip(['B1913','J0737'],cdata['pulsar_illustration']['benchmarks']):
  for case in benchmark['cases']:
   name='orbit_benchmark_'+tag+'_'+str(case['coefficient_squared'])
   if pyreports[name]['ratio_exact']!=case['power_ratio_exact']:raise RuntimeError('Benchmark differs from CAS')
 if 'intake_kinetic_root_fixed' in checked_names or r'\zeta=1/12' in tex:raise RuntimeError('Mixed-assignment root retained')

 counts=json.loads((P/'calculations/editorial_counts.json').read_text())
 abstract=tex.split(r'\begin{abstract}',1)[1].split(r'\end{abstract}',1)[0]
 abstract_words=len(re.sub(r'\$[^$]*\$','FORMULA',abstract).split())
 not_words=len(re.findall(r'\bnot\b',tex,re.I))
 if (abstract_words,not_words)!=(counts['abstract_words'],counts['current_not_words']):raise RuntimeError('Editorial counts stale')
 for name,s in [('manuscript',tex),('bibliography',bib)]:
  if any(ord(c)<32 and c not in '\n\t' for c in s):raise RuntimeError('Control character in '+name)
 keys=set(re.findall(r'@\w+\{([^,]+)',bib));cited={k for group in re.findall(r'\\cite\{([^}]+)\}',tex) for k in group.split(',')}
 if keys!=cited:raise RuntimeError('Missing/unused citation '+str(keys^cited))
 labels=re.findall(r'\\label\{((?:fig|tab):[^}]+)\}',tex)
 for label in labels:
  if r'\ref{'+label+'}' not in tex:raise RuntimeError('Unreferenced float '+label)
 figure_labels=[label for label in labels if label.startswith('fig:')]
 first_citations=sorted(figure_labels,key=lambda label:tex.index(r'\ref{'+label+'}'))
 if figure_labels!=first_citations:raise RuntimeError('Figures are not numbered in first-citation order')
 for token in ['R-S14a-01','radius 3','R4 remains','Author-inspection','\\evidence{','convergence trend','viewport=']:
  if token in tex:raise RuntimeError('Internal/obsolete prose: '+token)
 nums=json.loads((P/'NUMBER_PROVENANCE.json').read_text());displayed=0;estimates=0
 for r in nums:
  if not any(r['original'] in (P/name).read_text() for name in r['sources']):raise RuntimeError('Unpinned number '+r['original'])
  if r.get('kind')=='approximate_static_estimate':
   corpus='\n'.join((P/name).read_text() for name in r['sources'])
   if any(token not in corpus for token in r['support_tokens']):raise RuntimeError('Static estimate support missing')
   if r['tex'] not in tex:raise RuntimeError('Static estimate display missing')
   estimates+=1
   continue
  value=Decimal(r['original'])*Decimal(r.get('scale','1'));rounded=Decimal(r['rounded'])
  # Half of the final displayed decimal place, not a physical error tolerance.
  tolerance=Decimal(5).scaleb(rounded.as_tuple().exponent-1)
  if abs(value-rounded)>tolerance:raise RuntimeError('Incorrect rounding '+r['original'])
  if r['tex'] in tex:displayed+=1
  elif r.get('status')!='replaced_by_analytic_or_editorial_form':raise RuntimeError('Mapped display missing '+r['tex'])
 for name in ['build/manuscript.log','build/manuscript.blg']:
  log=(P/name).read_text()
  if re.search(r'(^!|Warning(?::|--)|Overfull \\[hv]box)',log,re.M):raise RuntimeError('Typesetting diagnostic in '+name)
 info=subprocess.check_output(['pdfinfo',str(P/'manuscript.pdf')],text=True)
 pages=int(re.search(r'^Pages:\s+(\d+)',info,re.M).group(1))
 if pages>27:raise RuntimeError('User page limit exceeded')
 text=subprocess.check_output(['pdftotext',str(P/'manuscript.pdf'),'-'],text=True)
 if '??' in text:raise RuntimeError('Unresolved PDF references')
 for token in ['constitutive','observed','periodic']:
  if token not in text:raise RuntimeError('Missing scope '+token)
 # Syntax/import inventory only; never import an experiment (some legacy files run on import).
 imports=set();sources=list((P/'evidence').rglob('*.py'))
 for file in sources:
  tree=ast.parse(file.read_text())
  for node in ast.walk(tree):
   modules=([node.module] if isinstance(node,ast.ImportFrom) and node.module else [n.name for n in node.names] if isinstance(node,ast.Import) else [])
   imports.update(m.split('.')[0] for m in modules)
 outputs=['calculations/DERIVATION_MAP.json','calculations/DERIVATION_MAP.md','calculations/derivation_steps.py','calculations/derivation_steps.wl','manuscript.tex','manuscript.pdf','references.bib','README.md','CLAIM_EVIDENCE.md','LITERATURE.md','AUTHOR_DECISIONS.md','REPRODUCIBILITY.md','requirements.txt','reproduce.py','render_figures.py','build.sh','snapshot_baseline.py','validate_package.py','NUMBER_PROVENANCE.json','SOURCE_MANIFEST.json','figures/provenance.json','calculations/verification.json','calculations/static_box_bias.py','calculations/static_box_provenance.json','calculations/derive_sympy.py','calculations/derive.wl','calculations/COVERAGE.md','calculations/static_collapse.py','calculations/static_collapse.json','calculations/single_mouth_probe.py','calculations/single_mouth_summary.py','calculations/single_mouth_probe.json']
 result={'baseline_commit':manifest['baseline_commit'],'snapshot_files_verified':len(manifest['files']),'active_baseline_pins_verified_by_snapshot':len(manifest['active_pin_checks']),'vector_figures':len(prov['figures']),'float_labels_referenced':labels,'bibliography_entries':len(keys),'number_mapping_records':len(nums),'rounded_displays_present':displayed,'approximate_static_estimates_traced':estimates,'static_box_cross_checks':len(pairs),'static_extension_rows':12,'static_historical_stdout_identical':True,'rounding_scope':'Half-last-place decimal serialization checks; not independent physical validation','python_source_count':len(sources),'python_import_inventory':sorted(imports),'mapped_display_blocks':len(blocks),'mapped_inline_groups':len(coverage['inline_groups']),'new_algebra_checks':len(checked_names),'algebra_check_names':checked_names,'algebra_engines':['SymPy','Mathematica'],'pdf_pages':pages,'warnings':False,'new_evolution_runs':13,'evolution_count_scope':'All thirteen Option B raw trajectories retained unchanged; zero evolutions in the pulsar/derivation revision','current_revision_evolution_runs':0,'formal_review_rounds':0,'commits_created':0,'review_status':'Formal two-leg review pending','artifacts_sha256':{n:sha(P/n) for n in outputs}}
 (P/'VALIDATION.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps({k:v for k,v in result.items() if k not in ('artifacts_sha256','python_import_inventory')}))
if __name__=='__main__':main()
