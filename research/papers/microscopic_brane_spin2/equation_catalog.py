#!/usr/bin/env python3
"""Complete display inventory with explicit limits on algebraic and dimensional coverage."""
from common import *
import re
# label | saved source | pointer | paired-check prefixes | dimensions | scope
SPEC=r'''
bounds|P3|/values||dimensionless|Imported observational comparison conventions
metric|e_probe|/shift_and_Sagnac|probe-common-cone|length squared|Definition of weak metric and shift sign
a1|a_a1|/tilt_fourier_operator|A1-pole|inverse propagator|Saved parent Hessian; partial fractions checked
a1stationary|a_a1|/stationary_metric|A1-Killing|metric components|Stationary geometry from saved full calculation; no new Killing-closure proof counted
a2spectrum|a_a2|/modes|A2-transverse|frequency squared|Transverse determinant roots; longitudinal roots from saved Hessian
a2static|a_a2|/far_static|A2-exterior|displacement L; strain 1|Exterior isotropic trace cancellation; fixed source preparation
a2cone|a_a2|/propagation|A2-birefringence,A2-isotropic-clock|dimensionless|Saved local optical eigenvalues and supplied material couplings; no arithmetic checks counted
pvweights|b_pv_scan|/rows|B-PV-sum,B-PV-mass|dimensionless weights|PV cancellation conditions
pvkernel|b_pv_scan|/rows|B-PV-UV,B-PV-covariant,PV-|dimensionless cutoff units|Asymptotic radial integrand and finite regulated quadratures
uvectors|b_dispersive_metric|/numerical||unit vector in x0 coordinates|Imported normalized prescriptions; saved response for both
inducedG|b_covariant||E2-heat,dim-EH|G: L cubed per M T squared|Covariant scalar reference and induced coefficient
c1spectrum|c_tensor|/helicity/C1_modes|C1-saved-kernel,C1-full-rank|frequency squared|Saved constrained kernels; independently checked dispersion substitutions
c1static|c_static_boost||C1-biharmonic,C1-dipole|Green function L; continuity density per T|Biharmonic Green function away from source; conservation premise
c2spectrum|c_tensor|/helicity/C2_modes|C2-saved-kernel,C2-full-rank|frequency squared|Full saved axial Hessian rank and reduced dispersion roots
c2static|c_static_boost||C2-Yukawa|dimensionless potentials|Partial fractions; source normalization from saved parent response
c2yukawa|c_static_boost||C2-Yukawa,C2-Bessel|angle 1|Yukawa denominator and Bessel derivative; saved line-of-sight normalization
c2shift|c_shift||dim-parent-C2|shift L per T|Saved constrained source solution; no new full inversion claimed
c2longitudinal|c_shift||C2-longitudinal|inverse ADM kinetic coefficient|Zero-curvature limit of finite-curvature longitudinal response
c2boost|c_static_boost|/boosted_pair|C2-boost|energy|Saved source reduction; tuned pair-coefficient checks
c2AB|c_static_boost|/boosted_pair|C2-boost,C2-alpha|inverse speed squared|Exact coefficient mapping on generic nonsingular branch
c2ppn|c_static_boost|/boosted_pair|C2-alpha|dimensionless|Exact alpha1 and small-delta alpha2 relation
dham|d_classical_v2|/hamiltonian|D1-Legendre,D1-G,dim-parent-Hamilton|brane energy density|Local integration-by-parts identity and transported constraint
ddrain|d_classical_v2|/static_flow|dim-drain,D1-bounded|energy; dimensionless density|Fixed-source ensemble; source/core normalization from saved calculation
drays|d_classical_v2|/weak_ray_derivation|D1-ray-|angle 1|Independent straight-ray integrals and impact-parameter derivatives
dintake|d_classical_v2|/static_flow|D1-distributed|M per L cubed T|Radial divergence of stipulated inverse-square-root flow
dloops|d_loops|/numerics|D1-residue,D1-|reference loop units|Frequency residues; remaining derivative combination and ultraviolet limits
dshifts|d_loops|/numerics|D1-UV,D1-a0,dim-loop,D1-loop|dimensionless|Finite quadratures, fixed-density ensemble, no phonon self energy
virial|e_probe|/virial_parent|probe-covariant|energy|Saved minimization; derivative and covariance consequences independently checked
probe|e_probe|/virial_parent|probe-optical,probe-mixed|dimensionless|Conditional coordinate inertia and shared energy-clock interpretation
bounce|e_probe|/bouncing_ray_checks|probe-bounce,bounce-|dimensionless|Flight-time quadrature and closed form against saved DOP853 trajectory
covrim|e_probe|/virial_parent|probe-covariant,probe-proper|dimensionless|Metric proper-tension scaling and virial locus
probecone|e_probe|/shift_and_Sagnac|probe-common-cone|frequency|First-order inverse-metric null cone
sagnac|e_probe|/shift_and_Sagnac|probe-Sagnac|time; frequency|Opposite-leg first-order travel time; loop topology supplied
cavity|e_probe|/rigid_coordinate_cavities|probe-scalar-spectrum,probe-Maxwell-spectrum|dimensionless fractional shift|Independent Dirichlet and PEC boundary integrals and characteristic polynomials
cover|e_boundary_check||E1-interval,E1-cover|boundary action density|Smooth interval plus actual reflected derivative jumps on periodic cover
junction|e_junction_variation||E1-DGP-junction,dim-bulk|brane stress|Saved full junction variation; DGP scalar projection independently checked
dgp|e_brane|/DGP_response|DGP-|dimensionless potentials|Two integral representations at saved separations; trace weight imported
dgpghost|e_brane|/DGP_response|E1-DGP-|inverse length squared|Branch substitution and mass degeneracy; ghost principal operator supplied
rsresponse|e_brane|/RS_response|E1-RS-bending|dimensionless metric|Saved Bessel response and bending derivation; no trace-arithmetic check counted
rspotentials|e_brane|/RS_response|RS-|dimensionless potentials|Positive Bessel spectral quadrature vs saved Macdonald response
rstension|e_brane||E1-DGP-junction|inverse length squared|Saved warped junction result; no new complete warped junction derivation
radion|e_brane|/radion_from_parent|E1-radion-normalization,E1-radion-potential|F: ML per T squared; Z: M per L T squared|Jordan-to-Einstein normalization; potential cancellation from saved parent
radionPPN|e_brane|/radion_from_parent|E1-radion-strength,E1-radion-BD|dimensionless|Scalar-strength to long-distance PPN conversion
sphere|e_heat_kernel|/spectral_heat_kernels|E2-spectrum|dimensionless heat density|Full truncated Euler--Maclaurin residuals including fractional powers; integer coefficient rows are dependent diagnostics
scalarheat|e_heat_kernel|/curved_background_inverse_problem|E2-spectrum-S4xi,E2-heat-scalar|a0:1; a1:L^-2; a2:L^-4|Spectral and endomorphism coefficients; total derivative from saved inhomogeneous insertion
heatpopulation|e_heat_kernel|/multiplet|E2-heat,E2-positive|dimensionless invariant weights|Independent invariant conversion; nonnegative population premise
heatcoeffs|e_heat_kernel|/multiplet|dim-EH,dim-R2,E2-threshold|A: ML/T^2; B,C: ML^3/T^2|Proper-time matching definitions and independently checked thresholds
wick|e_heat_kernel|/multiplet|E2-Wick|action|Sign convention argument in text; no trivial CAS multiplier check counted
poles|e_induced_metric|/Hessian_off_axis_and_poles|E2-pole,E2-residue,dim-tensor-mass|inverse length squared|Zeros and residues of supplied local projectors; no full nonlocal spectrum
pseudotensor|e_induced_metric|/quadratic_source_coordinate_test|E2-pseudotensor,E2-pullback|curvature in normalized coordinate jets|Full flat pullback and compensating linear Einstein tensor
qvac|e_foundations|/E2_q_variation|E2-q-response,dim-parent-q-susceptibility|vacuum density ML^-1T^-2|Fixed integration constant; nondegenerate susceptibility
flrw|e_induced_metric|/FLRW_parent_variation|E2-FLRW,dim-EH,dim-R2|brane energy density|Independent lapse Euler--Lagrange variation before gauge fixing
parenta1|a_a1|/parent_D|dim-parent-scalar,dim-parent-W-|action ML^2/T|Imported fixed parent; canonical field normalizations retained
parenta2|a_a2|/parent_linear_stresses|dim-parent-elastic,dim-parent-Cosserat,dim-parent-W-|brane energy density|Imported nonlinear material action; representative term dimensions
parentb|b_sqed_v3||dim-parent-scalar,dim-parent-W-|brane energy density|Imported charged dispersion and determinant measure
parentc1|c_tensor|/parents_and_axis_hessians|dim-parent-C1|brane energy density|Imported scalar-charge parent; saved axial Hessian used as data
parentc2|c_tensor|/parents_and_axis_hessians|dim-parent-C2|brane energy density|Imported quadratic ADM action; does not assert nonlinear completion
parentd|d_classical_v2||dim-parent-fluid,dim-parent-quantum,dim-parent-W-|brane energy density|Imported fluid action and constitutive exponents
pvfull|b_pv_scan|/rows|B-PV-density,PV-|dimensionless cutoff units|Full density identity from fs minus ft and paired quadratures; B-PV-UV checks only the leading large-q asymptote
dfrequency|d_loops|/numerics|D1-residue|reference loop units|Direct residue sums of rational frequency kernels
rsspectral|e_brane|/RS_response|RS-|dimensionless correction|Positive continuum integral vs saved oscillatory transform
heatinverse|e_heat_kernel|/curved_background_inverse_problem|E2-heat,E2-spectrum|normalized unit-radius coefficients|Independent spectral inverse and curvature-basis conversion
thresholds|e_heat_kernel|/multiplet/proper_time_mass_integrals|E2-threshold|I0:L^-4; I1:L^-2; I2:1|Derivative at proper-time lower endpoint; matching domain stated
'''
def main():
 root,out=cli();guarded();summary=read(root/'calculations/results/verification_summary.json');rows=[];spec={}
 for line in SPEC.strip().splitlines():
  label,stem,ptr,prefix,dim,scope=line.split('|');spec[label]=(stem,ptr,prefix,dim,scope)
 for filename in ['manuscript.tex','appendices.tex']:
  text=(root/filename).read_text()
  for m in re.finditer(r'\\begin\{equation\}(.*?)\\end\{equation\}',text,re.S):
   block=m.group(0);label=re.search(r'\\label\{eq:([^}]+)\}',block).group(1);stem,ptr,prefix,dim,scope=spec.pop(label)
   source='evidence/research/papers/relativistic_1pn_obstructions/OBSERVATIONAL_INPUTS.json' if stem=='P3' else MEAS+'paper4_stage1'+stem+'.json'
   pointer(read(root/source),ptr)
   checks=[r for r in summary['checks'] if any(r['id'].startswith(p) for p in prefix.split(',') if p)]
   rows.append({'id':'eq:'+label,'file':filename,'line':text.count('\n',0,m.start())+1,'tex':block,'source':source,'pointer':ptr,'source_sha256':sha(root/source),'status':'imported premise' if label.startswith('parent') or label in ['metric','uvectors','bounds'] else 'conditional probe relation' if label in ['virial','probe','covrim','bounce','cavity','sagnac','probecone'] else 'derived consequence','dimensions':dim,'scope':scope,'paired_check_ids':list(dict.fromkeys(r['id'] for r in checks if not r['negative_control'] and r['category']!='dimensional')),'dimensional_check_ids':[r['id'] for r in checks if r['category']=='dimensional' and not r['negative_control']],'coverage':'paired finite checks and saved derivation' if checks else 'saved derivation or imported definition; no additional paired algebra claimed'})
 assert not spec,spec
 write(out/'EQUATIONS.json',{'baseline':BASE,'scope':'Every numbered display. Structural integer/rational coefficients are exact algebraic constants, not hand-entered measured numbers. Dimension descriptions are coverage metadata, not extra counted tests. Incomplete new derivations are explicitly distinguished from saved accepted derivations.','equations':rows})
 print(json.dumps({'equations':len(rows)}))
if __name__=='__main__':main()
