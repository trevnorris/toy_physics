#!/usr/bin/env python3
"""Round-2 report/figure rendering from saved results; never evolves a field."""
import argparse,json
from pathlib import Path
import numpy as np
from path_b_b2_common import BASE,emit,encode
def fmt(x):
 if x is None:return '—'
 if isinstance(x,float):return format(x,'.12g')
 return str(x)
def table(head,rows):
 return '\n'.join(['| '+' | '.join(head)+' |','| '+' | '.join(['---']*len(head))+' |']+['| '+' | '.join(fmt(x) for x in row)+' |' for row in rows])+'\n'
def pick(cases,state,bc,R,h=.3,metric='gr'):
 return next(x for x in cases if x['state']==state and x['gauss_bc']==bc and x['R']==R and x['h']==h and x['metric']==metric)
def accel(c):return c['time_fits']['0:12']['z_CoE']['acceleration']/(-c['g'])
def plot(d,path):
 import matplotlib;matplotlib.use('Agg')
 import matplotlib.pyplot as plt
 r2=d['round2'];cases=r2['cases'];colors={'neutral':'#4c78a8','charged':'#e07b25','high_em':'#349568'}
 bcstyle={'flat':'--','curved_exact':'-'};bclabel={'flat':'flat BC','curved_exact':'curved BC'}
 fig,axes=plt.subplots(4,3,figsize=(17,19),constrained_layout=True);ax=axes.ravel()
 # Retained stationary observations, read from R1 data without recomputation.
 bottom=np.zeros(6);xx=np.arange(6)
 for sector,col in [('chi','#4c78a8'),('Phi','#72b7b2'),('EM','#f58518')]:
  vals=[]
  for b in d['boost']:
   q=b['rest_sectors'][sector];vals.append((q['E_box']+q['E_tail']+q['stress_zz_box']+q['stress_zz_tail'])/b['E_rest'])
  ax[0].bar(xx,vals,bottom=bottom,color=col,label=sector);bottom+=vals
 ax[0].set_xticks(xx,['N1','C1','high','partial','N2','C2']);ax[0].set(ylabel='sector P / (γ v Erest)',title='A  Preserved stationary boost result');ax[0].legend(fontsize=8,ncol=3)
 for name,col in colors.items():
  rr=sorted([x for x in d['gravity'] if x['state_id']==name],key=lambda x:x['kappa'])
  ax[1].plot([x['kappa'] for x in rr],[x['ADM_over_Eflat'] for x in rr],'.-',color=col,label=name)
 ax[1].set(xscale='log',xlabel='κgravity',ylabel='MADM / Eflat',title='B  Preserved physical self-binding');ax[1].legend(fontsize=8)
 for index,name in [(2,'charged'),(3,'high_em')]:
  for bc,col in [('flat','#b6572d'),('curved_exact','#245b9e')]:
   for h,marker in [(.3,'o'),(.15,'^')]:
    rr=sorted([x for x in cases if x['state']==name and x['gauss_bc']==bc and x['h']==h and x['metric']=='gr'],key=lambda x:x['R'])
    ax[index].plot([24/x['R'] for x in rr],[accel(x) for x in rr],marker+bcstyle[bc],color=col,label=f'{bclabel[bc]}, h={h:g}')
  ax[index].set(xlabel='24 / Rρ',ylabel='raw total-CoE a / (−g)',title=f'{chr(65+index)}  {name}: five boxes, both BCs');ax[index].legend(fontsize=7)
 for index,name in [(4,'charged'),(5,'high_em')]:
  target=name+'_minus_neutral';summary=r2['fit_summaries'][target]['common'];pars=summary['primary_parameters'];x=np.linspace(0,1,100)
  for bc,col in [('flat','#b6572d'),('curved_exact','#245b9e')]:
   for h,marker in [(.3,'o'),(.15,'^')]:
    rr=[z for z in r2['differences'] if z['state']==name and z['metric']=='gr' and z['gauss_bc']==bc and z['h']==h]
    ax[index].plot([24/z['R'] for z in rr],[z['windows']['0:12'] for z in rr],marker,color=col,label=f'{bclabel[bc]}, h={h:g}')
   pred=pars['a0']+pars[bc+'_c1_x']*x+pars[bc+'_c2_x']*x*x
   ax[index].plot(x,pred,bcstyle[bc],color=col,label=bclabel[bc]+' fitted h=0')
  ax[index].axhline(0,color='.6',lw=.7);ax[index].set(xlabel='24 / Rρ',ylabel='(a_state − a_neutral) / (−g)',title=f'{chr(65+index)}  {name}: joint grid/domain fit');ax[index].legend(fontsize=6.5,ncol=2)
 for i,target in enumerate(['charged_minus_neutral','high_em_minus_neutral']):
  for j,(bc,col) in enumerate([('flat','#b6572d'),('curved_exact','#245b9e'),('common','#363636')]):
   su=r2['fit_summaries'][target][bc];mid=su['primary_a0'];lo,hi=su['expanded_sensitivity_range'];y=3*i+j
   ax[6].plot([lo,hi],[y,y],color=col,lw=2);ax[6].plot(mid,y,'o',color=col)
 ax[6].axvline(0,color='.6',lw=.7);ax[6].set_yticks(range(6),['charged flat','charged curved','charged common','high flat','high curved','high common'],fontsize=8)
 ax[6].set(xlabel='double-limit acceleration difference',title='G  Model/subset/window sensitivity envelopes')
 for name,col in [('charged',colors['charged']),('high_em',colors['high_em'])]:
  for metric,ls in [('gr','-'),('lapse',':')]:
   rr=sorted([x for x in r2['boundary_core_comparisons'] if x['state']==name and x['metric']==metric and x['h']==.3],key=lambda x:x['R'])
   ax[7].plot([x['R'] for x in rr],[x['delta_Ez_R_over_gC'] for x in rr],'o'+ls,color=col,label=name+' '+metric)
 ax[7].set(xlabel='Rρ',ylabel='(Ez flat − Ez curved) Rρ / (g C)',title='H  Elliptic boundary field reaches core at t=0');ax[7].legend(fontsize=8)
 for bc in ['flat','curved_exact']:
  c=pick(cases,'charged',bc,36,.15);rr=c['samples'];tt=np.array([x['t'] for x in rr])
  for channel,col,label in [('z_charge_number','#349568','charge'),('z_matter_CoE','#4c78a8','matter'),('z_r_lt_12_CoE','#e07b25','r<12 energy')]:
   vals=np.array([x[channel]-x['z_CoE'] for x in rr]);ax[8].plot(tt,(vals-vals[0])/c['g'],bcstyle[bc],color=col,label=label+', '+bclabel[bc])
 ax[8].set(xlabel='τ',ylabel='relative centroid change / g',title='I  Core motion is not the global observable');ax[8].legend(fontsize=6.5,ncol=2)
 for name,col in [('charged',colors['charged']),('high_em',colors['high_em'])]:
  for bc in ['flat','curved_exact']:
   c=pick(cases,name,bc,36,.15);rr=c['samples'];tt=[x['t'] for x in rr];v=np.array([x['z_EM_CoE']-x['z_matter_CoE'] for x in rr])
   ax[9].plot(tt,(v-v[0])/c['g'],bcstyle[bc],color=col,label=name+', '+bclabel[bc])
 ax[9].set(xlabel='τ',ylabel='change of (zEM − zmatter) / g',title='J  EM–matter dipole response of released profile');ax[9].legend(fontsize=7)
 for name,col in colors.items():
  for bc in ['flat','curved_exact']:
   rr=sorted([x for x in cases if x['state']==name and x['metric']=='lapse' and x['gauss_bc']==bc],key=lambda x:x['R'])
   ax[10].plot([x['R'] for x in rr],[accel(x) for x in rr],'o'+bcstyle[bc],color=col,label=name+', '+bclabel[bc])
 ax[10].set(xlabel='Rρ, h=0.30',ylabel='raw total-CoE a / (−g)',title='K  Lapse-only: matched box and BC controls');ax[10].legend(fontsize=6.5,ncol=2)
 for name,col in colors.items():
  c=pick(cases,name,'curved_exact',96);rr=c['samples'];t=[x['t'] for x in rr];H=np.array([x['H'] for x in rr]);G=[max(x['Gauss_density_max'],1e-18) for x in rr]
  ax[11].semilogy(t,np.maximum(abs(H/H[0]-1),1e-18),color=col,label=name+' H')
  ax[11].semilogy(t,G,':',color=col,label=name+' Gauss')
 ax[11].set(xlabel='τ',ylabel='relative H drift / absolute Gauss density',title='L  Largest-box conservation, no Gauss projection');ax[11].legend(fontsize=6.5,ncol=2)
 for a in ax:a.grid(alpha=.2)
 fig.suptitle('Path B B2 • targeted Round-2 revision • unchanged parent/material • independent review pending',fontsize=15)
 fig.savefig(path,dpi=150);plt.close(fig)

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--input',required=True);ap.add_argument('--output',required=True);args=ap.parse_args();cfg=json.loads(Path(args.input).read_text())
 d=json.loads(Path(cfg['analysis']).read_text());r2=d['round2'];cases=r2['cases'];old=Path(cfg['round1_methods']).read_text()
 # Preserve stationary tables/derivations while correcting notation and interpretation.
 old=old.replace('**Author calculations; orchestrator audit and fresh independent Claude Opus review pending.**',
  '**Targeted author revision after the user-reported Round-1 verdict `REVISE`; fresh independent Claude Opus Round 2 review pending.**')
 old=old.replace('| metric path | a_E | p for R_coord | s_cov for coordinate surface tension |',
  '| metric path | a_E | p_R for R_coord | surface exponent: s_cov (isotropic), s_sigma (otherwise) |')
 note='\nNotation: `p_R` denotes the coordinate-radius scaling exponent. It is distinct from Paper 4’s rim dimension `p`. On the isotropic GR-like path, `A B²=c_local^(−1/2)`, so `s_cov=−1/2`, matching the supplied Paper 4 relation `s_cov=(1−p)/2` for a two-dimensional wall, `p=2`. The non-isotropic lapse-only and space-only surface exponents are named `s_sigma`. No locked-paper content was changed or consulted for this supplied comparison.\n\n'
 old=old.replace('The numerical solves treat occupied frequencies',note+'The numerical solves treat occupied frequencies')
 note='\n`M_Komar=M_ADM` is an exact identity for the complete stationary covariant solution and its asymptotically normalized exterior. The numerical comparison tests internal Einstein/matter/stress consistency. No separate boost of the self-gravitating solution at `kappa>0` was performed, so it is not an independent measurement of `M_in` there. The finite-coupling ratio `M_ADM/E_flat<1` is physical gravitational self-binding at unchanged charges.\n\n'
 old=old.replace('Numerics: adaptive `solve_bvp`',note+'Numerics: adaptive `solve_bvp`')
 old=old.replace('The covariant field-strength transformation gives',
  'The independent R2 supplement differentiates the pulled-back covariant 4-potential and separately computes `J^T F_rest J`; the full tensor residual vanishes. It supersedes the old boost script’s tautological numerical subtraction as evidence. The covariant field-strength transformation gives')
 old=old.replace('## 5. B2-D: live axisymmetric Hamiltonian dynamics',
  '## 5. B2-D: unchanged evolution equations and historical Round-1 measurements\n\nThe trajectory tables in this section retain the original Round-1 measurements. Their initial Gauss boundary was flat. The boundary mechanism is corrected below; new runs, core diagnostics, and joint extrapolations are in Section 6.')
 start=old.index('All evolutions run through `tau=12`.');end=old.index('\n\n### Observables',start)
 old=old[:start]+'''The historical runs used `tau=12`, `h=0.30,0.15`, `dt=h/10`, and cylinders `(Rrho,Zhalf)=(24,30),(48,54)`. Their initial variable-coefficient Gauss solve imposed **flat Coulomb Dirichlet data**. The elliptic solve communicates this boundary choice to the defect core at `t=0`; the core is therefore **not causally isolated from the initial boundary data**. Later hyperbolic propagation can remain free of reflected signals over the stated window, but that does not undo the initial `O(g C/R)` field. Both this field and the finite-domain electromagnetic stress/energy contribution affect the sign and coefficient of the offset. Missing exterior energy alone is not a complete attribution.''' + old[end:]
 old=old.replace('The charged core charge-center translation is much less box dependent than the global EM-inclusive centroid.',
  'The weak box dependence previously quoted for the charge center applies strictly to the **flat-boost endpoint velocities**. In flat-BC gravity drops the charge centroid can be more box dependent than total CoE. The corrected curved BC removes the leading injected core dipole field; component centroids can still show internal EM–matter dipole motion after release of a flat profile. Only total CoE and total momentum are used as global equivalence observables.')
 seen=False;lines=[];removed=0
 for line in old.splitlines():
  if line.startswith('| secondary_charged | 0.03 | 50 |'):
   if seen:removed+=1;continue
   seen=True
  lines.append(line)
 old='\n'.join(lines)+'\n';old=old.split('## 6. Execution, preservation and scope')[0]
 text=r'''## 6. Targeted Round-2 boundary and convergence revision

The user supplied the literal independent-review verdict **`REVISE`**, with no retirement triggered. The user reports independent reproduction of the stationary B2-A/B/C results and a line-by-line evolution-solver inspection without sign or metric-weight bugs. These are attributed review statements, not an author-generated review. The revision retains the parent action, material pairs, evolution Hamiltonian, species charges and integrator.

### 6.1 Exact initial exterior solution and the injected core field (B2)

For `W=B/A=exp(−k g z)`, `k=2` in the GR-like metric and `k=1` in the lapse-only metric, the new guarded SymPy derivation evaluates

\[
\phi_{ext}=\frac C r e^{(kg/2)(z-r)},\qquad
\rho^{-1}\partial_\rho(\rho W\partial_\rho\phi_{ext})+\partial_z(W\partial_z\phi_{ext})=0\quad(r>0).
\]

The weighted flux is exactly `−4 pi C`, and

\[
\phi_{ext}=C/r+(kgC/2)(z/r)-(kgC/2)+O(g^2).
\]

The constant term is a gauge offset; the dipole is not. On a spherical boundary, omitting it gives the illustrative interior error `delta phi=−kgC z/(2R)` and `delta E_z=+kgC/(2R)` at leading order. The cylinder coefficient is measured below rather than assumed equal to the spherical value. The exact formula is the point-source fundamental solution, with `C=alpha(Qhat_+−Qhat_−)/(4 pi)` fixed by the B1 state; it is not an exact multipole completion for an extended source in a varying metric.

`gauss_bc="flat"` retains the old initializer, and is the default for old configs. `gauss_bc="curved_exact"` changes only the initial Dirichlet ghost potential to the expression above. The solve still uses the full variable coefficient and the sampled canonical charge density. There is one initial Gauss solve and no later projection, Coulomb solve, damping, retuning or extra term.

### 6.2 Coverage and measured raw accelerations

The GR-like sequence has `g=2e-4`, `tau=12`, `Zhalf=Rrho+6`, five coarse boxes `Rrho=24,36,48,72,96` at `h=0.30`, and three fine boxes `24,36,48` at `h=0.15`, for neutral, charged and higher-EM states under both BCs. Lapse-only controls use both BCs at `Rrho=24,48`, `h=0.30`. Eleven compatible Round-1 cases are reused without replay; 49 new PDE runs supply the remaining cells. Time step remains `dt=h/10`. All tables display 12 significant digits; complete raw values are archived.

'''
 text+=table(['state','metric','BC','Rrho','h','origin','raw a/(−g)','Pimp slope/(−g H0)'],[[x['state'],x['metric'],x['gauss_bc'],x['R'],x['h'],x['origin'],accel(x),x['total_momentum_fit']['Pz_improved']['slope_over_minus_g_Hinitial']] for x in cases])
 text+='\nMatched composition differences use total CoE, with no flat-control or target-value subtraction:\n\n'
 text+=table(['state minus neutral','metric','BC','Rrho','h','(a_state−a_neutral)/(−g)'],[[x['state'],x['metric'],x['gauss_bc'],x['R'],x['h'],x['windows']['0:12']] for x in r2['differences']])
 text+='\n### 6.3 Core diagnostics, boundary mechanism and internal dipole motion (N5–N7)\n\n'
 text+='The new cases save full time histories of matter-only, charge-number, `r<12` energy, chi, trapped-wave and EM centroids, as well as total CoE/momentum. The old compatible cases provide only saved initial/final core fields; those are reevaluated without initialization, Gauss solving or evolution. No missing core history is interpolated or manufactured. Their endpoint total-energy/CoE reconstruction residuals are retained.\n\n'
 text+=table(['state','metric','Rrho','h','Ez core flat','Ez core curved','difference × R/(g C)'],[[x['state'],x['metric'],x['R'],x['h'],x['flat_initial_core_Ez'],x['curved_initial_core_Ez'],x['delta_Ez_R_over_gC']] for x in r2['boundary_core_comparisons']])
 text+='\nRaw endpoint centroid displacements, before any component subtraction:\n\n'
 text+=table(['state','metric','BC','Rrho','h','Δz total','Δz matter','Δz charge','Δz r<12'],[[x['state'],x['metric'],x['gauss_bc'],x['R'],x['h']]+[x['endpoint_displacements'][ch] for ch in ['z_CoE','z_matter_CoE','z_charge_number','z_r_lt_12_CoE']] for x in cases])
 text+='\nReleasing a flat-space profile in the external metric can excite an internal EM–matter dipole oscillation. The component/core centroids measure this internal response; they need not share the instantaneous or fitted acceleration of the complete system. The archive gives relative-centroid ranges and sampled turning-point counts, not a claimed normal-mode frequency from this short window. The figure shows both core-relative motion and EM–matter displacement. Only **total CoE and total momentum** enter the global comparison.\n\n'
 text+='The lapse-only table uses matched `h=0.30` at both boxes and both BCs. It is not compared to a different-resolution GR preparation without labeling that difference. Its smaller dipole coefficient (`k=1`) and measured boundary/box dependence are retained explicitly above.\n\n'
 text+='### 6.4 Joint grid/domain extrapolation and uncertainty (B1)\n\n'
 text+='Let `x=24/Rrho` and `q=(h/0.30)^2`. Each BC is first fit on the coarse grid to `a_h0+c1 x+c2 x²`. The primary joint-grid fit is\n\n'
 text+='`y = a0 + c1 x + c2 x² + q(d0+d1 x)`.\n\n'
 text+='For a common infinite-radius limit, `a0` and `d0` are shared between BCs while each BC has its own finite-radius `c1,c2,d1`. The coefficients are all free; neither unit acceleration nor zero composition difference is imposed. The primary composition results fit paired `(a_state−a_neutral)/(−g)` directly at matched grids/boxes/BCs. The archive also contains separate absolute-acceleration fits.\n\n'
 text+='Measured second-order grid shifts and fixed-box Richardson values are:\n\n'
 text+=table(['state','BC','Rrho','coarse a/(−g)','fine a/(−g)','measured h² coefficient','fixed-box h→0'],[[x[k] for k in ['state','gauss_bc','R','coarse_a_over_minus_g','fine_a_over_minus_g','measured_h2_coefficient','fixed_box_Richardson_h0']] for x in r2['grid_shifts']])
 text+='\nThe analysis policy was saved before inspecting the new PDE results. Sensitivity fits use inverse-radius/grid-shift degree pairs `(2,0),(2,1),(2,2),(3,1)`, all boxes, `Rmin=36`, each leave-one-box-out subset, and time windows `[0,12]`, `[2,12]`, `[0,10]`. Only deficient-rank or nonpositive-residual-dof fits are excluded. The expanded envelope is the union of each admissible fit’s intercept ± twice its residual-scaled fit SE; the unexpanded model/window range is also given. These are **deterministic numerical sensitivity ranges, not statistical confidence intervals**. No model is selected or rejected because its limit is near a desired physical value.\n\n'
 rows=[]
 for target,summ in r2['fit_summaries'].items():
  for bc in ['flat','curved_exact','common']:
   s=summ[bc];rows.append([target,bc,s['coarse_only_quadratic']['a0'],s['primary_a0'],s['primary_fit_SE'],s['primary_fit_rms'],str(s['model_fit_window_range']),str(s['expanded_sensitivity_range']),s['admissible_sensitivity_fits']])
 text+=table(['target','BC fit','coarse R→∞','joint h→0,R→∞','fit SE','RMS residual','model/window range','expanded range','fits'],rows)
 text+='\nEvery coefficient, singular value, residual, covariance, observation list and exclusion is retained in `analysis.json.gz` under `round2.fits`. The inverse-radius continuation is empirical over the prescribed weak-gradient sequence (`g Rrho<=0.0192`); it is not proof of a uniform large-`gR` limit of this non-asymptotically-flat external metric.\n\n'
 text+='### 6.5 Conservation and review dispositions\n\n'
 text+=table(['state','metric','BC','Rrho','h','max |ΔH|/H','max |ΔQ+|/Q+','max |ΔQ−|/Q−','max Gauss density'],[[x['state'],x['metric'],x['gauss_bc'],x['R'],x['h']]+[x['global_summary'][k] for k in ['max_H_relative_drift','max_Qp_relative_drift','max_Qm_relative_drift','max_Gauss_density']] for x in cases])
 text+='\n| Finding | Author revision supplied for Round 2 |\n|---|---|\n| B2 | Exact weighted exterior and flux derived; configurable curved Dirichlet data; initial core-field mechanism measured and attribution corrected |\n| B1 | Five coarse and three fine boxes, both BCs; separate and common free limits with explicit model/grid/window uncertainty for charged and higher-EM states |\n| N1 | Repeated stationary box row deduplicated; its N=600 and N=1200 independent checks retained in one analysis entry |\n| N2 | Potential-derivative and tensor-pullback routes replace the old tautological subtraction as magnetic-field evidence; old boost run retained |\n| N3 | `p_R`, non-isotropic `s_sigma`, and isotropic Paper-4 `s_cov=−1/2` distinction made explicit |\n| N4 | Komar/ADM equality identified as exact stationary consistency; no separate boosted self-gravitating `M_in` claim |\n| N5–N6 | Flat-boost endpoint statement scoped; gravity core/EM–matter motion distinguished from global equivalence observables |\n| N7 | Matched lapse-only box/BC controls tabulated |\n\n'
 text+='![Visually inspected revised figure](figures/path_b_stage2_b2.png)\n\n## 7. Preservation, resources and stopping\n\n'
 text+='All 50 Round-1 guarded run records and raw outputs are preserved without replay. Historical source/report/figure/derived-analysis versions are retained with their original hashes where a current artifact is replaced. The original `analysis` run’s raw output and archived version remain available; the current derived analysis view carries the deduplicated stationary entry plus the new `round2` dataset. The manifest retains the first 50 run-history entries verbatim, appends new guarded runs, and records explicit historical-path resolutions for replaced artifacts.\n\n'
 text+='Every new CAS, PDE, numerical analysis, plotting and array-archival job uses the required guard, pool, 2 GiB cap, zero swap and no wall/CPU/inactivity deadlines. Raw values precede numerical validity checks; no desired physical result is asserted. Exact commands, inputs, source versions, outcomes, sampled peaks and kernel HWM appear in the manifest. The unchanged 880 B1 hashes and all preserved/new B2 hashes are verified at packaging. No preregistration contents, locked papers, Stages 1A–1E, paused R4 step 10, held-out 2PN or blind R3 are altered.\n\n'
 text+='This remains a test of the specified covariant parent with supplied gravitational coupling/background, not a derivation of `G_ind` or two-mouth Newtonian attraction. **STOP uncommitted against the B1 checkpoint for orchestrator audit and fresh independent Claude Opus Round 2 review.** No new review clearance is claimed.\n'
 Path(cfg['methods']).write_text(old+text)
 charged=r2['fit_summaries']['charged_minus_neutral'];high=r2['fit_summaries']['high_em_minus_neutral']
 new=[x for x in cases if x['origin']=='round2_new'];maxH=max(x['global_summary']['max_H_relative_drift'] for x in new);maxQ=max(x['global_summary']['max_Qp_relative_drift'] for x in new);maxG=max(x['global_summary']['max_Gauss_density'] for x in new)
 findings=f'''# Path B Stage B2 — targeted Round-2 revision

**Author revision packaged uncommitted; independent Round 2 review pending.** Base: `{BASE}`. The user-reported Round-1 verdict was **`REVISE`**, with no retirement triggered. All 50 prior run records/raw outputs are preserved; no completed run was replayed. The preregistration remains unread.

The stationary B2-A/B/C calculations are retained. This revision corrects the live PDE initialization and convergence analysis. The exact weighted-Gauss exterior is `phi=C exp[(kg/2)(z−r)]/r`, with `k=2` for GR-like and `k=1` for lapse-only metrics. SymPy verifies its exterior equation and flux. The omitted `+(kgC/2) z/r` dipole in flat boundary data injects an `O(gC/R)` core field **at initialization**. Later causal separation from reflected waves does not remove it; missing exterior energy alone was an incomplete explanation.

The revised study reuses 11 compatible cases and adds 49 guarded PDE runs: five coarse boxes, three fine boxes, both initial Gauss BCs, and matched lapse-only controls. Material parameters, parent terms and evolution equations are unchanged. Total CoE and total momentum are the global observables; matter, charge, `r<12` energy and EM centroids diagnose internal dipole motion after release of a flat profile. Old cases supply saved core endpoints only.

Free-limit fits combine `1/R`, `1/R²` and measured `h²` shifts. No unit acceleration or zero composition difference is imposed. The primary common-BC doubly extrapolated `(a_state−a_neutral)/(−g)` is:

| state | common-limit estimate | expanded common-fit sensitivity range | envelope including separate-BC fits |
|---|---|---|---|
| charged | {charged['common']['primary_a0']} | {charged['common']['expanded_sensitivity_range']} | {charged['all_BC_model_envelope']} |
| higher EM | {high['common']['primary_a0']} | {high['common']['expanded_sensitivity_range']} | {high['all_BC_model_envelope']} |

Ranges include prespecified polynomial/grid-correction choices, omitted-box tests, time windows and residual fit uncertainty. They are numerical sensitivity envelopes, not confidence intervals or proof of uniform convergence at large `gR`.

New-run maxima: relative energy drift `{maxH}`, relative Q+ drift `{maxQ}`, absolute Gauss-density residual `{maxG}`. Full raw accelerations, composition differences, core diagnostics, lapse controls and all fit coefficients/residuals are in the methods/data. The genuine potential-derived Lorentz-field check, stationary-row deduplication, `p_R`/`s_sigma` notation and exact Komar/ADM stationarity interpretation address N1–N7.

Read [methods](path_b_stage2_b2_methods.md), [revised figure](figures/path_b_stage2_b2.png), and `research/pde_ledger_v3/_measurements/path_b_stage2_b2.json`. The package supplies a corrected test of the assumed covariant parent; it does not derive `G_ind` or the force between draining mouths. **STOP for orchestrator audit and fresh independent Claude Opus Round 2 review. No commit or push.**
'''
 Path(cfg['findings']).write_text(findings)
 plot(d,cfg['figure'])
 emit(args.output,{'base_commit':BASE,'findings':cfg['findings'],'methods':cfg['methods'],'figure':cfg['figure'],'deduplicated_markdown_rows':removed,
  'charged_summary':charged,'high_em_summary':high,'new_run_conservation_maxima':{'H_relative':maxH,'Qp_relative':maxQ,'Gauss_density_absolute':maxG},'physics_target_assertions':0})
 print(json.dumps({'charged_common':charged['common'],'high_em_common':high['common'],'new_conservation_maxima':[maxH,maxQ,maxG]},default=encode),flush=True)
if __name__=='__main__':main()
