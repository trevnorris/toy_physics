#!/usr/bin/env python3
"""Claims link exact displays, immutable source selectors and finite checks."""
from common import *

def main():
 root,out=cli();guarded();equations=read(root/'EQUATIONS.json')['equations'];claims=[]
 for r in equations:
  claims.append({'id':'P4-'+r['id'][3:],'statement':r['scope'],'kind':r['status'],'equations':[r['id']],'evidence':[{'path':r['source'],'pointer':r['pointer'],'sha256':r['source_sha256']}],'new_checks':r['paired_check_ids'],'qualification':r['coverage']})
 extra=[('A2-loops','Generic photoelasticity generates cutoff-dependent probe splitting; the pure material-pullback cancellation does not equalize input speeds','a_loops','/numerical','Massive scalar derivatives are off-shell at zero external momentum; kappa_c=0 is the loop preparation.'),('B-metric','The TT speed ratio grows with cutoff and the gauge kernel fails for the two normalized preferred-vector prescriptions','b_dispersive_metric','','Divergent frequency contacts are not assigned finite zeros; no finite constrained nonlinear metric theory established.'),('B-scalar-gauge','Coulomb-gauge off-shell scalar derivative coefficients are not an on-shell scalar-light cone measurement','b_sqed_v3','/regulator_scope','Photon regulator and instantaneous subtraction choices remain explicit.'),('D-core','A literal point drain at positive quantum pressure has core-dependent divergent density response','d_classical_v2','/static_flow','The weak exterior expansion does not determine the homogeneous Yukawa coefficient or microscopic core.'),('D-backreaction','Resting matter produces contact or Yukawa density response; a divergence-free spin source does not source potential flow','d_classical_v2','/static_backreaction','Prescribed source reduction, not autonomous mouth motion.'),('probe-EM-compatible','Trapped-wave mechanics is compatible with two-sided dual-EM charge and magnetism without continuous mass intake','e_probe','/virial_parent','Conditional compatibility; no new compact charge, stability or microscopic inertia derivation.')]
 for name,statement,stem,ptr,qualification in extra:
  source=MEAS+'paper4_stage1'+stem+'.json';pointer(read(root/source),ptr)
  claims.append({'id':'P4-'+name,'statement':statement,'kind':'conditional consequence of saved fixed-parent calculation','equations':[],'evidence':[{'path':source,'pointer':ptr,'sha256':sha(root/source)}],'new_checks':[],'qualification':qualification})
 prereg='evidence/docs/notes/paper4_stage1_preregistration_2026-12-01.md'
 for name,statement,kind in [('gates','M1-M7 definitions and A-E retirement or conditional retention','imported preregistered criteria and derived gate assessment'),('no-go','Every specified A-D parent fails necessary gates; no theorem about every preferred-frame theory','scoped derived consequence'),('paths','Path A nonlocal determinant/vacuum relaxation and Path B relativistic defect inertia/covariant rim are open; 2PN and blind R3 remain held out','open frontier')]:
  claims.append({'id':'P4-'+name,'statement':statement,'kind':kind,'equations':[],'evidence':[{'path':prereg,'locator':'Sections 2-3 and accepted class outcome entries','sha256':sha(root/prereg)}],'new_checks':[],'qualification':'Gate outcomes rely on saved fixed-parent results. No held-out data accessed.'})
 reviews=[{'stage':s,'literal_verdict':v,'scope':scope,'source':prereg,'source_sha256':sha(root/prereg)} for s,v,scope in [('1A','SCOPED CLEAR','Historical class-A artifacts and specified loop/source checks'),('1B','REVISE','Historical PV claim precision; audited closeout folded corrections without a new review verdict'),('1C','REVISE','Historical dimensional prose; audited fold retained the expected point-particle volume offset'),('1D','SCOPED CLEAR','Historical fluid, ray, loop and canonical-sector calculations'),('1E','SCOPED CLEAR','Historical braneworld, covariant induced gravity and cavity calculations')]]
 data={'baseline':BASE,'claims':claims,'numeric_provenance':'NUMBER_PROVENANCE.json','figure_provenance':'figures/FIGURE_MANIFEST.json','historical_reviews':reviews,'review_label':'AI-assisted independent technical reviews, not external peer review','new_package_review':'Round 2 literal verdict REVISE, per user-provided independent non-author Claude Opus review and orchestrator-audit summary: zero physics errors or number drift; B2, B3 and eight non-blocking findings closed. Remaining spectral-check repair and supplied polish are recorded in reviews/ROUND2_DISPOSITION.md. Full review text was not supplied here. Fresh orchestrator audit and Round 3 non-author review remain pending.'}
 write(out/'CLAIM_EVIDENCE.json',data)
 lines=['# Paper 4 claim–evidence map','','Source baseline: `'+BASE+'`. New checks are finite implementations of shared mathematical constructions; they do not independently establish a microscopic parent.','']
 for r in claims:
  lines+=['## '+r['id'],'',r['statement']+'.','', '**Status:** '+r['kind']+'. '+r['qualification'], '']
  for e in r['evidence']:lines+=['- Evidence: `'+e['path']+'` '+e.get('pointer',e.get('locator',''))+'; SHA-256 `'+e['sha256']+'`.']
  lines+=['- New checks: '+(', '.join('`'+i+'`' for i in r['new_checks']) or 'none; source-backed scope stated above')+'.','']
 lines+=['## Review scope','',data['review_label']+'. '+data['new_package_review'],'']
 for r in reviews:lines+=['- '+r['stage']+': literal **'+r['literal_verdict']+'** — '+r['scope']+'.']
 (out/'CLAIM_EVIDENCE.md').write_text('\n'.join(lines)+'\n')
 print(json.dumps({'claims':len(claims)}))
if __name__=='__main__':main()
