#!/usr/bin/env python3
"""Select completed stored summaries into TeX tables; never evolves a model.

Numbers are emitted as registry macro references. Null observables stay absent.
Run under the shared guard with explicit package input and table output paths.
"""
import argparse,hashlib,json
from pathlib import Path

def main():
 p=argparse.ArgumentParser();p.add_argument('--input',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args()
 root=a.input.resolve();out=a.output.resolve();out.mkdir(parents=True,exist_ok=True)
 opath=root/'calculations/option_b/optics/summary_results.json';epath=root/'calculations/option_b/em/summary_results.json'
 optics=json.loads(opath.read_text());em=json.loads(epath.read_text())
 p4=root/'calculations/option_b/pass4/optics/results'
 revised=json.loads((p4/'summary_results.json').read_text());modal=json.loads((p4/'modal_uniform_results.json').read_text());binary=json.loads((p4/'binary_modal_results.json').read_text())
 if revised.get('status')!='completed' or revised.get('missing'):raise ValueError('Complete Pass 4 optical summary required for tables')
 if binary.get('status')!='completed':raise ValueError('Complete binary modal control required for tables')
 def val(key):return r'$\val{'+key+'}$'
 def table(file,caption,label,columns,heading,rows,foot='',size=r'\small'):
  text=(r'\begin{table}[!htbp]\centering'+size+'\n'+r'\caption{'+caption+r'}\label{'+label+'}\n'
        +r'\begin{tabular}{@{}'+columns+r'@{}}\toprule'+'\n'+heading+r'\\\midrule'+'\n'
        +'\n'.join(' & '.join(row)+r'\\' for row in rows)+'\n'+r'\bottomrule\end{tabular}'+'\n'+foot+'\n'+r'\end{table}'+'\n')
  if any(ord(ch)<32 and ch not in '\n\t\r' for ch in text):raise ValueError('Control character in generated TeX: '+file)
  (out/file).write_text(text)
  print(json.dumps({'table':file,'rows':rows,'sha256':hashlib.sha256(text.encode()).hexdigest()}),flush=True)
 rows=[]
 fields=[('Position','X'),('Velocity','velocity'),('Acceleration','acceleration'),('Total force','total_force'),('Per-source electric force','electric_force_by_source'),('Per-source magnetic force','magnetic_force_by_source'),('Uniform electric field','uniform_E')]
 for title,key in fields:rows.append([title,val('ob-em-e1_L64-'+key+'-maxabs'),val('ob-em-e2_L64-'+key+'-maxabs')])
 table('maxwell_check.tex',r'Maximum absolute component discrepancies between the standard and dual electromagnetic implementations at 31 common integer-time samples over $0\le t\le30$. Values have the native units of each row; source-force arrays include self and partner terms. Peak comparisons refer to stored times, rather than bounds between samples.', 'tab:maxwellcheck','lrr','Observable & Attraction & Repulsion',rows)
 rows=[]
 for level,title in [('coarse',r'$768\times121$'),('primary',r'$1536\times241$'),('refined',r'$3072\times481$')]:
  cells=[title,val('p4-sharp-uniform_group_speed-'+level)]
  for shape in ['thin','thick']:
   for key in ['half_input_delay','flux_mean_delay']:
    prefix='+' if shape=='thin' else ''
    cells.append('$'+prefix+r'\val{p4-sharp-'+shape+'-'+key+'-'+level+'}$')
  rows.append(cells)
 for suffix,title in [('order',r'Observed order $p$'),('richardson',r'Richardson estimate')]:
  cells=[]
  field='observed_order' if suffix=='order' else 'richardson_estimate'
  cells.append(val('p4-sharp-uniform_group_speed-'+suffix) if revised['three_mesh']['uniform_group_speed'][field] is not None else r'---')
  for shape in ['thin','thick']:
   for key in ['half_input_delay','flux_mean_delay']:
    cells.append(('$+'+r'\val{p4-sharp-'+shape+'-'+key+'-'+suffix+'}$' if suffix=='richardson' and shape=='thin' else val('p4-sharp-'+shape+'-'+key+'-'+suffix)) if revised['three_mesh'][shape][key][field] is not None else r'---')
  rows.append([title]+cells)
 rows.append(['Continuum reference',val('ob-sharp-discrete_group_speed-continuum'),'$+\\val{thintheory}$','$+\\val{p4-spectral-refined-thin-midpoint}$','$-\\val{thicktheory-absolute}$',val('p4-spectral-refined-thick-midpoint')])
 table('sharp_convergence.tex',r'Sharp-interface three-mesh sequences. Each delay is the shaped guide minus its matched uniform reference. Speed is the semidiscrete center-frequency diagnostic; arrivals jointly refine space and time. Three-level orders and Richardson estimates assume a leading-error expansion without assigning its order.', 'tab:delay','lrrrrr',r'Mesh / estimate & Group speed & \shortstack{Thin\\half-input} & \shortstack{Thin\\flux mean} & \shortstack{Thick\\half-input} & \shortstack{Thick\\flux mean}',rows, r'\smallskip\par\footnotesize The last row uses the carrier group ray for half-input timing and the refined packet-energy-weighted midpoint-frequency reference for flux means. The flux-mean references at coarse, primary and refined meshes are $(\val{p4-spectral-coarse-thin-midpoint},\val{p4-spectral-primary-thin-midpoint},\val{p4-spectral-refined-thin-midpoint})$ for thinning and $(\val{p4-spectral-coarse-thick-midpoint},\val{p4-spectral-primary-thick-midpoint},\val{p4-spectral-refined-thick-midpoint})$ for thickening. They assume complete-window, lossless, adiabatic, reflection-free propagation; both frequency conventions are archived. A dash preserves an undefined estimator.')
 rows=[]
 band='actual_semidiscrete_carrier__0.0025'
 critical=r'empty' if binary['cases']['width_0_binary']['critical_bands'][band]['empty'] else val('p4-binary-critical-global')
 rows.append(['0 (binary)']+[val('p4-binary-'+field) for field in ['vg-spatial','T','left','central','right']]+[critical])
 for width in ['0','4','8','16','32']:
  case='width_0_cut' if width=='0' else 'width_'+width;band='actual_semidiscrete_carrier__0.0025'
  critical=r'empty' if modal['cases'][case]['critical_bands'][band]['empty'] else val('p4-uniform-'+width+'-critical-global')
  rows.append(['0 (cut)' if width=='0' else width]+[val('p4-uniform-'+width+'-'+field) for field in ['vg-spatial','T','left','central','right']]+[critical])
 table('width_sweep.tex',r'Uniform interface controls at the common finite observation time $t=\val{p4-uniform-0-time}$. Group speed is the semidiscrete spatial-eigenmode derivative; midpoint temporal values are separately archived. The binary row changes the phase-assignment law, while the other rows retain interval averaging. Detector throughput $T$ and final spatial energy fractions have different meanings: the detector lies beyond the right-region boundary.', 'tab:widths','lrrrrrc',r'$\ell$ / assignment & $v_g$ & $T$ & $E_L/E_0$ & $E_C/E_0$ & $E_R/E_0$ & $E_{\rm band}/E_0$',rows,r'\smallskip\par\footnotesize The band excludes pure phases and uses $|f-f_*(\omega_{\rm carrier})|\le0.0025$ at the actual semidiscrete carrier. Its positive energy includes selected edges and adjacent $U$ kinetic energy. An empty band means no selected mesh edge, not zero continuum absorption. Strict spatial partitions omit boundary nodes. Binary assignment gives tangential/normal brane coefficient measures $\val{p4-binary-fx-brane-measure}/\val{p4-binary-fw-brane-measure}$, versus $\val{p4-binary-prior-fx-brane-measure}/\val{p4-binary-prior-fw-brane-measure}$ under interval averaging; these are discrete measures, not inferred physical thicknesses.')
 rows=[]
 for key,title in [('A','Open attachment'),('B','Closed-loop attachment'),('C',r'Refined 1\% mismatch')]:
  rows.append([title]+[val('p4-attachment-'+key+'-'+field) for field in ['longitudinal','corner','harmonic']])
 for key,title in [('M1','Symmetric offsets'),('M2','Single-spring offsets'),('M3','Gaussian source')]:
  rows.append([title]+[val('null-'+key+'-'+field) for field in ['longitudinal','corner','harmonic']])
 table('null_split.tex',r'Post-drive bare-null energy split in native lattice units. The first three rows use instrumented attachment evolutions; the final three use fixed-operator rest offsets. Each is a trapezoidal mean over its specified post-drive sample window. The open attachment remains engaged and includes reactive motion.', 'tab:nullsplit','lrrr',r'Protocol & Longitudinal & Corner slider & Harmonic',rows,r'\smallskip\par\footnotesize Longitudinal bare-null motion is an obstruction under the continuum electromagnetic map; corner motion is internal. Closed-loop bare-null motion is at roundoff. The map has not been established for every finite-wavevector raw lattice velocity, so this table does not imply full-lattice magnetic Gauss closure.')
 rows=[]
 for law,title,prefix in [('zero','Zero','p5-'),('pole','Pole','p6-')]:
  for width in [8,4,2]:
   key=prefix+'ell-'+str(width)+'-n-'
   rows.append([title if width==8 else '',str(width),val(key+'800-gamma-theory')]+[val(key+str(n)+'-fit0-gamma-ratio') for n in [100,200,400,800]])
  rows.append(['',r'$\ell\to0$',r'---']+[val('p6-an-'+law+'-fit-n'+str(n)+'-intercept') for n in [100,200,400,800]])
 table('absorption.tex',r'Conservative sharp-profile launch at $r=0.30$: theoretical amplitude rates and measured/theoretical ratios. Both laws use the first declared window $0.4\le\gamma_{\rm th}t\le1.8$ and a free-intercept log-survival fit. The $\ell\to0$ rows fit the three widths linearly with equal weights.', 'tab:absorption','llrrrrr',r'Law & $\ell$ & $\gamma_{\rm th}$ & $n=100$ & $200$ & $400$ & $800$',rows,r'\smallskip\par\footnotesize The finest intercepts confirm both leading thin-layer rates within $1\%$. Three-width extrapolations are leading-order diagnostics, not rigorous continuum error bounds. Total energy is conserved; coherent survival decays before recurrence. Alternate windows and midpoint checks are in Appendix~\ref{app:opticalbudget}.')
 rows=[]
 for i,energy in enumerate([r'$2.5\,\mathrm{eV}$',r'$1\,\mathrm{GeV}$',r'$1\,\mathrm{TeV}$']):
  rows.append([energy]+[val('p5-an-wall-'+shape+'-'+str(i)+'-width-bound-m') for shape in ['linear','quintic','tanh']])
 table('interface_wall.tex',r'Conditional upper interface widths in metres at the reference geometry and minimum resonance-energy benchmark. All entries use $2\alpha_{\rm abs}c\le H_{\rm cosm}$ and the low-frequency sharp-power formula. Compact ramp widths and the tanh scale length are distinct conventions.', 'tab:interfacewall','lrrr',r'Identified photon energy & Linear ramp & Quintic & Tanh scale',rows,r'\smallskip\par\footnotesize These zero-grading bounds are tightened by $\val{p6-an-pole-zero-low-frequency-ratio}$ for the symmetric positive-energy pole law. Sub-Planck extrapolations diagnose the local continuum interpretation, not resolved lengths. The alternative amplitude-path criterion $\alpha_{\rm abs}10^{26}\,\mathrm m\le1$ multiplies every bound by $\val{p5-an-amplitude-to-energy-path-width-factor}$.')
 rows=[]
 for factor in [1,10,100]:
  prefix='p5-an-trade-'+str(factor)+'-'
  rows.append([val(prefix+key) for key in ['H-over-lb','ag','E0-min-GeV','lb-upper-m','alphaH','betaH']])
 table('guide_tradeoff.tex',r'Coupled guide targets at three thickness ratios, with the same dimensionless material law. Each row separately identifies its low-frequency speed with $c$; the rows are alternative physical calibrations. The resonance-energy lower bound comes from quadratic dispersion.', 'tab:tradeoff','rrrrrr',r'$H/\ell_b$ & $a_g$ & $\hbar\omega_{0,\min}\ (\mathrm{GeV})$ & $\ell_{b,\max}\ (\mathrm m)$ & $\alpha_H$ & $\beta_H=2/\alpha_H$',rows,r'\smallskip\par\footnotesize At fixed SI material coefficients, changing $H$ changes $v_0$; it cannot simultaneously leave $v_0=c$ in all rows. The large-thickness floor is $a_g=\rho_{\rm rat}/2$, so the frequency lower bound relaxes by at most $\val{p5-an-large-H-maximum-frequency-relaxation}\%$ for this material ratio.')
 rows=[
 ['G1: internal kinetic universality',r'MICROSCOPE quadrature uncertainty $\val{an-MICROSCOPE_quadrature_uncertainty}$ \cite{Touboul2022}.',r'Without complete stress sourcing, $-2\Delta K_{\rm int}/(Mc^2)$ gives $\val{p5-an-kinetic-G1-anomaly}$ for an illustrative $10^{-6}$ contrast: $\val{p5-an-kinetic-G1-uncertainty-ratio}$ times the uncertainty.'],
 ['Local graded-interface absorption',r'$2\alpha_{\rm abs}c\lesssim H_{\rm cosm}$ with physical-photon and minimum resonance-scale identifications.',r'Both zero and pole grading fail the width wall (Table~\ref{tab:interfacewall}); the pole tightens it by $\val{p6-an-pole-zero-low-frequency-ratio}$. This class requires sharp coexistence or a nonlocal law.'],
 ['G1: EM binding universality',r'MICROSCOPE: $\eta_{\rm Ti,Pt}=\val{an-MICROSCOPE_eta_central}$, $\sigma_{\rm stat}=\val{an-MICROSCOPE_sigma_stat}$ and $\sigma_{\rm syst}=\val{an-MICROSCOPE_sigma_syst}$ (one sigma) \cite{Touboul2022}.',r'Imposed $\Delta f_{\EM}=0.002$ gives sensitivity $\val{an-WEP_EM_coupling_sensitivity}$ from quadrature uncertainty $\val{an-MICROSCOPE_quadrature_uncertainty}$; the static deficit differs from $\kappa$.'],
 ['G2: tensor/light speed',r'GW170817: $\val{an-GW170817_lower_fraction}\le(c_{\rm gw}-c)/c\le\val{an-GW170817_upper_fraction}$, with the specified source-lag assumptions \cite{Abbott2017}.',r'A gapless tensor channel and speed locking at order $10^{-15}$ must be supplied.'],
 ['Quadratic guide dispersion',r'LHAASO GRB 221009A: subluminal $E_{{\rm QG},2}>\val{an-LHAASO_subluminal_EQG2_GeV}\,\mathrm{GeV}$ (95\%) \cite{LHAASO2024}.',r'With $E=\hbar\omega$ used only for this identification, Eq.~\eqref{eq:dispersion} requires $\hbar\omega_0\gtrsim\val{an-LHAASO_reference_energy_lower_GeV}\,\mathrm{GeV}$.'],
 ['Bulk damping',r'Imposed Hubble-path transparency criterion $\Gamma_{\rm loss}\lesssim H_{\rm cosm}$, with $H_{\rm cosm}=\val{an-illustrative_H_cosm_per_second}\,\mathrm{s}^{-1}$.',r'$\gamma_b/I_b\lesssim\val{an-transparency_damping_upper_per_second}\,\mathrm{s}^{-1}$ and, with the dispersion identification, $Q\gtrsim\val{an-reference_quality_factor_lower}$. An imposed optical-depth criterion.'],
 ['Thickness delay as gravity',r'Cassini: $\gamma_{\rm PPN}-1=\val{an-Cassini_gamma_minus_one}\pm\val{an-Cassini_gamma_uncertainty}$ \cite{Bertotti2003}.',r'If thickness supplies the optical metric, $\delta H/H\simeq\val{an-PPN_GR_thickness_coefficient}|\Phi|/c^2$; the PPN factor $1+\gamma_{\rm PPN}$ must match.'],
 ['Time-even chiral order',r'The historical GRB-polarization constraint $|\xi|<\val{an-Toma_xi_upper_example}$ uses a specified source/distance model and nonreduced Planck mass \cite{Toma2012}.',r'The physical-photon map $\lambda=2\xi\ell_{\rm Pl}$ gives $|\lambda|<\val{p4-an-chiral_lambda_bound_m}\,\mathrm m$. A protecting symmetry for the independent optical overlap remains a hypothesis.'],
 ['Charge/gravity hierarchy',r'Equal-particle $|F_e|/|F_g|$: electron $\val{an-electron_electric_gravity_force_ratio}$; proton $\val{an-proton_electric_gravity_force_ratio}$ from central standard constants \cite{CODATA2022}.',r'$E_{\rm neut}+E_{\rm col}\ge0$ implies $\lambda_e(1+\zeta)$ exceeds the ratio. Negative collar binding removes the bound.']]
 table('observational_targets.tex',r'Uncalibrated conditional targets using physical light/gravity identifications. These comparisons do not quantize the PDEs. Published uncertainties, confidence limits and imposed criteria are distinguished.', 'tab:targets',r'>{\raggedright\arraybackslash}p{0.19\textwidth}>{\raggedright\arraybackslash}p{0.36\textwidth}>{\raggedright\arraybackslash}p{0.395\textwidth}','Obligation & Observation or imposed criterion & Conditional requirement',rows,size=r'\footnotesize')
 # Identity/selection checks follow emission, without a physics target assertion.
 if optics['incomplete_runs']:raise ValueError('Incomplete optical input')
 if not any(r['test']=='window' for r in em['rows']):raise ValueError('No completed EM comparison windows')

if __name__=='__main__':main()
