#!/usr/bin/env python3
"""Explicit claim-to-evidence map; no computation of physics."""
import argparse,json,hashlib
from pathlib import Path
CLAIMS=[
('C01','S1 closed-stress WEP is conditional on universal conformal coupling and closure.','unified_1pn_stage1_algebra',None,'laue scalarparent','External supports and reservoirs must be included; not general open-drain WEP.'),
('C02','S1 parent and on-shell field kernel feed the near-zone pair action; its apsidal ratio is minus one sixth and scalar null bending vanishes.','unified_1pn_stage1_summary',[0],'scalarparent sourceweight s1coeff','Parent source, curvature and temporal-coefficient ablations within the omega-squared/k-fourth family propagate through the paired construction. Fourier Green identities and conservative near-zone expansion are declared; not a microscopic derivation or independent clearance.'),
('C03','S2 test-mass fitting fails the unequal-mass functional form.','unified_1pn_stage1_algebra',[6],'scalarpair s2ratio s2ppn','Exact weak-body action mapping; gamma_eff is not a photon parameter. Weak-field bounds retain their preparation assumptions.'),
('C04','S2 boost coefficients match the semi-conservative orbital PPN action.','unified_1pn_stage1_orbits',None,'boost s2ppn','The action supplies the coefficients; coordinate comparisons remain supporting controls, not PPN likelihoods.'),
('C05','S3 adiabatic ringing is negligible relative to its impulsive control.','unified_1pn_stage1_orbits',[48,49],'laue','Stored Newtonian energy, not measured relativistic inertial mass.'),
('C06','Weaker-field orbital offsets scale approximately by a quarter.','unified_1pn_stage1_strength_summary',[0,1,2],'delaunay metriccoeff','Offsets are Hamiltonian-truncation artifacts, not physical 2PN predictions.'),
('C07','Five independent constitutive exponents are required for the stated clock/ruler/mass match.','unified_1pn_stage1_algebra',[9],'clocks clockexponents coordmass','Fixed charge and hbar, atomic ansatz and declared throat clock; no atomic derivation.'),
('C08','Equal optical rays can coexist with unmatched clock and fine-structure slopes.','unified_1pn_stage1_algebra',[9],'clocks clockexponents','Potential slope differs from annual drift. Lange and Filzinger inputs verified; zero atomic redshift conflicts with Vessot and Delva.'),
('C09','Overall slab softening preserves static profile and range while reducing reciprocal force.','unified_1pn_stage2_derivations',None,'slabfunctional slabEL slabmatch slabscale','No lower tension bound supplied. Cassini-sized force allowance is a benchmark, not a direct fit to the optically active slab.'),
('C10','Quadratic optical matching requires an added nonlinear law and breaks linear superposition.','unified_1pn_stage1_algebra',[8],'optics opticaldeflection nonlinear','Isotropic-coordinate optical match only. GR also has nonlinear cross terms; this cross term is not an independent comparison or full 2PN test.'),
('C11','The medium-density floor is conditional on drain/push identifications.','unified_1pn_stage1_algebra',[17,18],'densityfloor','The declared radial drain normalization fixes 4pi. Saved SI floors are conditional, not measured substrate densities.'),
('C12','Unconstrained T1 has five healthy gapless modes but no static dust force.','unified_1pn_stage1_quadrupole',[2],'t1','Spatial STF stress coupling is the tested law; adding dust sourcing changes it.'),
('C13','T1 unwanted power is order unity in both point and Gaussian preparations.','unified_1pn_stage2_derivations',[14],'t1 t1power','Extra-channel sum excludes TT itself; prescribed source, fixed normalization.'),
('C14','Full FP mass-term detuning gives heavy/tachyonic ghost poles and five ordinary massive modes.','unified_1pn_stage2_derivations',None,'fpaction fppoles','Generic-wavevector ten-component Hessian and negative trace-source residues; old alternative pole numbers adjudicated wrong.'),
('C15','Massless trace/vector detunings expose extra scalar or negative-kinetic directions.','unified_1pn_stage2_derivations',None,'fpdetunings','Signs depend on specified normalization and detuning; tuned massless constraint removes the scalar.'),
('C16','Ghost-free massive FP has the vDVZ discontinuity.','unified_1pn_stage2_derivations',None,'fpdetunings','Newton-normalized linear source exchange; no Vainshtein calculation.'),
('C17','T2_lin plus declared T2_EH verifies GR by construction.','unified_1pn_stage1_summary',[10,11],'metriccoeff wave','Imposed constraints, EH self-coupling and nonlocal TT projection are not medium evidence.'),
('C18','The mass-quadrupole source is four-conserved but is a signed prescribed perturbation.','unified_1pn_stage1_quadrupole',[0,1,2],'quadsource','No autonomous positive-density binary or material backreaction.'),
('C19','Continuum TT near-zone terms explain most finite-radius amplitude/power deviations.','unified_1pn_stage2_derivations',[13],'ttkernels ttpolar','Infinite-space steady comparator, no fitted normalization or PDE replay; no grid-convergence proof.'),
('C20','Before-center plus-polarization Gaussian arrival is mostly causal; the earlier fraction falls approximately as inverse radius squared and identifies the nonlocal TT precursor.','unified_1pn_stage2_derivations',[15,16,17],'ttkernels ttpolar','B2 correction retained; projected strain alone is not a local GR causality test.'),
('C21','Aether zero-PPN surfaces do not remove extra modes or establish nonlinear viability.','unified_1pn_stage2_corridor2_pf_and_binary',[0,1,2],'aether aetherzero aetherlimit','Exact zero-PPN path has divergent vector speed and vanishing scalar speed squared; raw scalar endpoint is 0/0. Finite-PPN models need separate analysis.'),
('C22','Requested and published Cherenkov endpoints give distinct c13 intervals.','unified_1pn_stage2_corridor2_pf_and_binary',[4,5,6,7],'aetherzero','Requested 1e-15 is distinct from Moore-Nelson conservative 2e-15; no joint likelihood.'),
('C23','Bulk-loaded optical and tensor speeds require a physical common response.','unified_1pn_stage2_corridor2_pf_and_binary',[8],'aetherzero clockexponents','Thickness tolerance assumes fixed tensor speed. Differential Shapiro test separately constrains flat-GW/GR-optical delay under the published potential/emission assumptions.'),
('C24','T3a missing-binding WEP bound does not apply to stationary closed-stress T3b.','unified_1pn_stage1_bounds',[0,1,2],'bounds laue','Approximate composition model, uniform Earth and conservative single-observable envelope.'),
('C25','T3b linear Einstein-frame matter law gives gamma, beta and apsidal expressions.','unified_1pn_stage1_algebra',None,'t3b','Other curvature changes beta; f_sc alone does not specify general scalar-tensor dynamics.'),
('C26','Cassini restricts a long-range closed-stress scalar fraction under the declared calibration.','unified_1pn_stage1_bounds',[0,1,2],'bounds yukawa','One solar calibration radius; finite-range curve is not a radio-link/ephemeris fit.'),
('C27','Frozen Eot-Wash vector boundary agrees with published unit-strength crossing at plot precision.','unified_1pn_stage1_bounds',[3],'yukawa','Published apparatus curve only, no extrapolation or new experimental limit.'),
('C28','Eccentric scalar radiation has multiple monopole/dipole harmonics and a separate universal quadrupole.','unified_1pn_stage2_corridor2_pf_and_binary',[9,66],'kepler moments powers threshold','Fixed Newtonian orbit/charges; retained T3a monopole not a complete interfering PN amplitude.'),
('C29','Binary charge limits are separate one-channel positive-power comparisons.','unified_1pn_stage2_summary',[0,1],'moments powers','Illustrative budgets and Delta s=0.2 example; no sensitivities inferred, mass rerun or simultaneous channel saturation. Freire inputs verified.'),
('C30','Dominant long-range scalar drainage is excluded in the tested completions; conditional Paper 1 results survive.','unified_1pn_stage2_summary',None,'s1coeff bounds t3b powers','Residual scalar may be weak, canceled or locally screened; no universal T3a bound on all completions.'),
('C31','Dimensional compatibility does not identify matter or supply calibration.','cross_sector_trilogy_dimensional_audit',None,'conventions trilogyunits','Historical 110+98 compatible and 3 invalid distinguished; new display coverage explicit.'),
('C32','Paper 4 must fix one parent action and hold complete 2PN and blind R3 out of sample.',None,None,'','Methodological handoff only; no microscopic candidate, paused-run continuation or blind-data access.'),
('C33','Dense equilibrium substrate requires gravitational decoupling while localized energy remains universally coupled.',None,None,'densityfloor','Conditional density mismatch motivates an unperformed vacuum obligation; Volovik supplies an analogy, not a solution.'),
('C34','A microscopic tensor completion must name its Weinberg-Witten premise escape and protect infrared Lorentz symmetry radiatively.',None,None,'','Literature constraints and an unperformed obligation, not a calculation of a candidate medium.')]

EXTRA_PREFIXES={
 'C01':['display.laue_product','laue.'],
 'C02':['kernel.','s1.','conformal.'],
 'C03':['s2.testmass_fit','s2.nu_independent_chi','s2.nu_form_residual','s2.fitted_boost_coefficient'],
 'C09':['display.slab_soft_scale','display.slab_Cassini_beta_upper'],
 'C11':['display.density_'],
 'C12':['t1.moving_dust'],
 'C14':['fp.trace_'],
 'C22':['display.c13_'],
 'C23':['display.shapiro_'],
 'C29':['display.J1738_'],
 'C31':['dim.','inherited.']}

LITERATURE_LINKS={'C01':['Giulini2008','EinsteinFokker1914'],'C03':['Will2018','Nordtvedt1987','FreireWex2024'],'C04':['Will2018'],'C08':['Vessot1980','Delva2018','Filzinger2023'],'C11':['Planck2020'],'C19':['FlanaganHughes2005'],'C20':['FlanaganHughes2005'],'C21':['Oost2018','Nordtvedt1987','FreireWex2024'],'C23':['Abbott2017'],'C24':['Wagner2012'],'C26':['Adelberger2003'],'C29':['Will2018'],'C33':['Planck2020','Volovik2003'],'C34':['WeinbergWitten1980','Collins2004','Carlip2014','Barcelo2011']}

def main():
 p=argparse.ArgumentParser();p.add_argument('--input',required=True);p.add_argument('--output',required=True);a=p.parse_args();root=Path(a.input);out=Path(a.output);rows=[]
 catalog={row['id']:row for row in json.loads((root/'EQUATIONS.json').read_text())['equations']}
 paired_path='calculations/results/verification_summary.json';paired=json.loads((root/paired_path).read_text())
 def evidence(path,pointers,**extra):
  if not pointers or any(not ptr for ptr in pointers):raise ValueError('Whole-file evidence pointers are prohibited')
  blob=json.loads((root/path).read_text())
  for ptr in pointers:
   obj=blob
   for part in ptr:obj=obj[part]
  return dict(path=path,sha256=hashlib.sha256((root/path).read_bytes()).hexdigest(),pointers=pointers,**extra)
 for key,claim,file,indices,eqs,scope in CLAIMS:
  links=[];equations=eqs.split()
  if key=='C30':indices=[0,1]
  if file and indices is not None:
   path='evidence/research/pde_ledger_v3/_measurements/'+file+'.json'
   links.append(evidence(path,[['rows',i] for i in indices],role='Immutable measurements / historical comparator'))
  prefixes=[prefix for eq in equations for prefix in catalog[eq]['cas_prefixes']]+EXTRA_PREFIXES.get(key,[])
  selected=[(i,r) for i,r in enumerate(paired['checks']) if any(r['id'].startswith(prefix) for prefix in prefixes)]
  if selected:
   links.append(evidence(paired_path,[['checks',i] for i,r in selected],record_ids=[r['id'] for i,r in selected],role='Current Paper 3 paired records; both expressions and classification retained. Summary sources hash both raw engine files.'))
  if key=='C20':links.append(evidence('NUMBER_PROVENANCE.json',[['numbers','TT-absolute-precursor-exponent']],role='Local three-radius log-log reduction; literal frozen operands, source hash and formula retained'))
  if key=='C31':links.append(evidence('calculations/dimension_spec.json',[['checks'],['inherited'],['symbols']],role='Explicit dimensional operands and registry; not physical calibration'))
  if key in LITERATURE_LINKS:
   literature=json.loads((root/'LITERATURE_VERIFICATION.json').read_text())['records']
   links.append(evidence('LITERATURE_VERIFICATION.json',[['records',i] for i,r in enumerate(literature) if r['id'] in LITERATURE_LINKS[key]],role='Primary-source access record; numerical or theoretical scope explicitly stated.'))
  if key=='C12':links.append(evidence('evidence/research/pde_ledger_v3/_measurements/unified_1pn_stage1_quadrupole.json',[['config','K_div_over_K']],role='Immutable material-modulus preparation'))
  if key in {'C03','C08','C11','C23','C29'}:
   keys={'C03':['alpha2-solar','alpha1-benchmark'],'C08':['Delva-mean','Delva-sigma','Filzinger-mean','Filzinger-sigma'],'C11':['rho-critical'],'C23':['Shapiro-lower','Shapiro-upper'],'C29':['sensitivity-example']}[key]
   links.append(evidence('OBSERVATIONAL_INPUTS.json',[['values',k] for k in keys],role='Explicit primary input or labeled contextual example; source scope in same file'))
  if key in {'C32','C33','C34'}:
   ledger=json.loads((root/'PARAMETER_LEDGER.json').read_text())
   links.append(evidence('PARAMETER_LEDGER.json',[['rows',i] for i,r in enumerate(ledger['rows']) if r['id'] in {'C32':['P4','P4-VAC','P4-IR'],'C33':['P4-VAC'],'C34':['P4-IR']}[key]],role='Fixed-parent-action obligation, not a physics result'))
  if not links:raise ValueError('Unmapped claim '+key)
  rows.append(dict(id=key,claim=claim,evidence=links,equations=equations,qualification=scope,review_status='Round 2 SCOPED CLEAR for the pre-polish revision; current Path 1 revision and three-item polish await verification; review records are AI-assisted, not external peer review'))
 (out/'CLAIM_EVIDENCE.json').write_text(json.dumps({'baseline':'e3c81cde406460a86b25678e42a64454a8d12e36','schema_version':2,'claims':rows},indent=2)+'\n')
 text=['# Claim–evidence map','', 'Immutable checkpoint `e3c81cde`. Round 2 verdict: **SCOPED CLEAR** for the pre-polish revision. Current Path 1 revision and three-item polish await verification. Review records are AI-assisted, not external peer review. Current paired records and frozen measurements have separate selectors. No empty whole-file pointers are permitted.','']
 for r in rows:
  text+=['## '+r['id']+' — '+r['claim'],'']
  for item in r['evidence']:
   ids=item.get('record_ids',[])
   display=', '.join('`'+x+'`' for x in ids) if len(ids)<75 else str(len(ids))+' explicitly indexed records (see JSON; dimensional components are not separate physical proofs)'
   text+=['- ['+item['path']+']('+item['path']+'): '+(display if ids else str(item['pointers']))+'. '+item['role']]
  text+=['','Displays: '+', '.join(r['equations'])+'.',r['qualification'],'']
 (out/'CLAIM_EVIDENCE.md').write_text('\n'.join(text)+'\n');print(len(rows))
if __name__=='__main__':main()
