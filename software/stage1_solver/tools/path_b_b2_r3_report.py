#!/usr/bin/env python3
"""Render R3 analysis and plots from saved guarded results, without replay."""
import argparse,json
from pathlib import Path
import numpy as np
from path_b_b2_common import BASE,emit,encode
def fmt(x):
 if x is None:return '—'
 return format(x,'.12g') if isinstance(x,float) else str(x)
def table(head,rows):return '\n'.join(['| '+' | '.join(head)+' |','| '+' | '.join(['---']*len(head))+' |']+['| '+' | '.join(fmt(x) for x in row)+' |' for row in rows])+'\n'
def compact(s):return {'estimate':s['primary'].get('intercept'),'model_range':s['model_range'],'expanded_range':s['expanded_sensitivity_range'],'fit_SE':s['primary'].get('intercept_SE')}
def figure(d,found,path):
 import matplotlib;matplotlib.use('Agg')
 import matplotlib.pyplot as plt
 r=d['round3'];cases=r['cases'];colors={'neutral':'#4c78a8','charged_minus_neutral':'#d16a28','high_em_minus_neutral':'#258875'}
 fig,axes=plt.subplots(4,3,figsize=(18,19),constrained_layout=True);ax=axes.ravel()
 for panel,target in [(0,'charged_minus_neutral'),(1,'high_em_minus_neutral')]:
  for bc,col,mark in [('flat','#b6572d','s'),('curved_exact','#245b9e','o')]:
   for R,ls in [(48,'--'),(96,'-')]:
    x=next(z for z in r['slopes'] if z['target']==target and z['metric']=='gr' and z['bc']==bc and z['R']==R and z['h']==.3)
    ax[panel].plot(np.array(x['g'])*1e4,x['y'],marker=mark,ls=ls,color=col,label=f'{bc}, R={R}')
  ax[panel].set(xlabel='g × 10⁴, h=0.30',ylabel='(a_state − a_neutral)/(−g)',title=f'{chr(65+panel)}  {target.split("_")[0]}: measured gradient dependence');ax[panel].legend(fontsize=7)
 for panel,target in [(2,'charged_minus_neutral'),(3,'high_em_minus_neutral'),(4,'neutral')]:
  labels=[]
  for i,(bc,route) in enumerate([('flat','direct'),('flat','analytic'),('curved_exact','direct'),('curved_exact','analytic')]):
   s=r['summaries'][target][bc][route];lo,hi=s['expanded_sensitivity_range'];mid=s['primary'].get('intercept');col='#b6572d' if bc=='flat' else '#245b9e'
   ax[panel].plot([lo,hi],[i,i],color=col,lw=2);ax[panel].plot(mid,i,'o' if route=='direct' else 'D',color=col);labels.append(bc+' '+route)
  ax[panel].axvline(1 if target=='neutral' else 0,color='.5',lw=.8);ax[panel].set_yticks(range(4),labels,fontsize=7)
  ax[panel].set(xlabel='g→0, h→0, R→∞ intercept',title=f'{chr(65+panel)}  {target}: separate-BC limits')
 for target,col in colors.items():
  rr=[x for x in r['grid_ladders'] if x['target']==target and x['bc']=='curved_exact' and x['g']==.0002]
  for x in rr:
   ps=[p['p'] for tri in x['generalized_Richardson'] for p in tri['p_roots']]
   ax[5].plot([x['R']]*len(ps),ps,'o',mfc='none',color=col,label=target if x is rr[0] else None)
 ax[5].axhline(2,color='.5',lw=.8);ax[5].set(xlabel='Rρ',ylabel='measured generalized Richardson p',title='F  Third/fourth spatial resolutions');ax[5].legend(fontsize=7)
 for target,col in [('charged_minus_neutral',colors['charged_minus_neutral']),('high_em_minus_neutral',colors['high_em_minus_neutral'])]:
  rr=[x for x in r['BC_slope_differences'] if x['target']==target and x['metric']=='gr' and x['h']==.3]
  ax[6].plot([x['R'] for x in rr],[x['curved_minus_flat_slope'] for x in rr],'o-',color=col,label=target+' measured')
  ax[6].axhline(rr[0]['analytic_uniform_prediction'],color=col,ls=':',label=target+' analytic uniform term')
 ax[6].set(xlabel='Rρ, h=0.30',ylabel='d(relative acceleration difference)/dg',title='G  Uniform boundary-field slope check');ax[6].legend(fontsize=6.5)
 # Keep Panel H's original observable but distinguish overlapping compositions.
 for name,col,marker,fill,ms in [('high_em','#258875','D','#258875',5),('charged','#d16a28','o','none',10)]:
  for metric,ls in [('gr','-'),('lapse',':')]:
   rr=sorted([x for x in d['round2']['boundary_core_comparisons'] if x['state']==name and x['metric']==metric and x['h']==.3],key=lambda x:x['R'])
   ax[7].plot([x['R'] for x in rr],[x['delta_Ez_R_over_gC'] for x in rr],marker=marker,mfc=fill,ms=ms,mew=1.5,ls=ls,color=col,label=name+' '+metric)
 ax[7].set(xlabel='Rρ',ylabel='(Ez flat − Ez curved) Rρ/(g C)',title='H  Core field: open charged / filled high-EM');ax[7].legend(fontsize=7)
 for target,col in [('charged_minus_neutral','#d16a28'),('high_em_minus_neutral','#258875')]:
  for bc,ls in [('flat','--'),('curved_exact','-')]:
   rr=sorted([x for x in r['slopes'] if x['target']==target and x['metric']=='gr' and x['R']==48 and x['bc']==bc],key=lambda x:x['h'])
   ax[8].plot([x['h']**2 for x in rr],[x['slope_per_g'] for x in rr],'o'+ls,color=col,label=target.split('_')[0]+' '+bc)
 ax[8].set(xlabel='h², Rρ=48',ylabel='measured g slope',title='I  Crossed gradient/grid controls');ax[8].legend(fontsize=7)
 labels=[];n=0
 for target,col in [('charged_minus_neutral','#d16a28'),('high_em_minus_neutral','#258875')]:
  for bc in ['flat','curved_exact']:
   s=r['summaries'][target][bc]['fixed'];lo,hi=s['expanded_sensitivity_range'];ax[9].plot([lo,hi],[n,n],color=col,lw=2);ax[9].plot(s['primary'].get('intercept'),n,'o',color=col)
   ax[9].plot(s['analytic_g2_shift'],n,'x',ms=9,color='black');labels.append(target.split('_')[0]+' '+bc);n+=1
 ax[9].set_yticks(range(4),labels,fontsize=7);ax[9].set(xlabel='fixed-g continuum/domain intercept',title='J  g=2×10⁻⁴: dots measured, crosses boundary term')
 for target,col in list(colors.items())[1:]:
  for bc,marker in [('flat','s'),('curved_exact','o')]:
   x=next(z for z in r['slopes'] if z['target']==target and z['metric']=='lapse' and z['bc']==bc)
   ax[10].plot(np.array(x['g'])*1e4,x['y'],marker+'--' if bc=='flat' else marker+'-',color=col,label=target.split('_')[0]+' '+bc)
 ax[10].set(xlabel='g × 10⁴, Rρ=48, h=.30',ylabel='relative composition difference',title='K  Lapse-only gradient controls');ax[10].legend(fontsize=6.5,ncol=2)
 rr=[x for x in cases if x['origin'].startswith('round3')];x=np.arange(len(rr));H=[z['global_summary']['max_H_relative_drift'] for z in rr];Ga=[z['global_summary']['max_Gauss_density'] for z in rr]
 ax[11].semilogy(x,H,'.',label='max relative energy drift');ax[11].semilogy(x,Ga,'.',label='max absolute Gauss density');ax[11].set(xlabel='new run index (full mapping in manifest)',ylabel='drift / constraint residual',title='L  All new runs: conservation');ax[11].legend(fontsize=7)
 for a in ax:a.grid(alpha=.2)
 fig.suptitle('Path B B2 • Round 3: boundary uniform field and zero-gradient limits • independent review pending',fontsize=15)
 fig.savefig(path,dpi=150);plt.close(fig)
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--input',required=True);ap.add_argument('--output',required=True);args=ap.parse_args();cfg=json.loads(Path(args.input).read_text());d=json.loads(Path(cfg['analysis']).read_text());f=json.loads(Path(cfg['foundations']).read_text());r=d['round3'];old=Path(cfg['round2_methods']).read_text()
 old=old.split('## 7. Preservation, resources and stopping')[0]
 old=old.replace('**Targeted author revision after the user-reported Round-1 verdict `REVISE`; fresh independent Claude Opus Round 2 review pending.**','**Targeted author revision after the user-reported Round-2 verdict `REVISE`; fresh independent Claude Opus Round 3 review pending.**')
 old=old.replace('no Round-2 review is claimed','the user reports a narrow Round-2 `REVISE`; no Round-3 verdict is claimed')
 old=old.replace('## 6. Targeted Round-2 boundary and convergence revision','## 6. Historical Round-2 boundary and convergence revision\n\nRound-2 raw values and tables are retained for provenance. The fixed-g shared-intercept model in Section 6.4 is **superseded** by Section 7; it is not a current physical estimate.')
 needle='### 6.2 Coverage and measured raw accelerations'
 correction=r'''**Round-3 correction (B1-R2):** expanding the same exterior through second order gives

\[
\phi_{ext}=C/r+(kgC/2)(z/r-1)+(kg)^2 C(z-r)^2/(8r)+O(g^3).
\]

Its second-order term contains `−(kg)^2 C z/4`, giving a uniform interior field `E_z^(2)=+(kg)^2 C/4` independent of box radius. Thus `curved_exact` removes the leading `O(g C/R)` dipole mismatch but introduces an `R`-independent `O(g² C)` field. Its contribution to relative acceleration is

`delta[a/(−g)] = −(k/2)^2 g alpha Q_net²/(4 pi E_rest)`.

The flat Dirichlet boundary does not supply this uniform second-order boundary term. A common fixed-g intercept for the two BCs is therefore mis-specified. Section 7 gives the direct gradient test, separate fixed-g limits, and two routes to the zero-gradient continuum/domain limit. No physical intercept is fixed to zero or one.

'''
 old=old.replace(needle,correction+needle)
 text='## 7. Targeted Round-3 gradient and resolution revision\n\n'
 text+='The user reports literal independent Round-2 verdict **`REVISE`**, narrow and analysis-level, with earlier B2/N1–N7 and B1 in substance closed. These are attributed review statements. The stationary B2-A/B/C stack and all 110 prior run records/raw outputs are untouched. The axisymmetric evolution source is also unchanged from Round 2. New scripts read existing states and saved trajectories; none replay B1 or prior B2 runs.\n\n'
 text+='### 7.1 Symbolic uniform-field term and independently computed coefficient\n\n'
 text+='The guarded SymPy supplement expands the actual exponential, differentiates its linear-in-z term, substitutes `C=alpha Qnet/(4 pi)`, and divides the force `Qnet E_z` by `−g E_rest`. It also verifies a spherical interior polynomial that matches the curved-minus-flat boundary expansion through second order. Its weighted-Laplace residual begins at third order, establishing that the linear second-order field reaches the interior. The remaining even-in-z second-order terms are retained symbolically; the coefficient below identifies the uniform contribution, not every finite-box effect.\n\n'
 text+=table(['state','metric','k','Qnet','Erest','predicted d[a/(−g)]/dg'],[[p[k] for k in ['state','metric','k','Q_net','E_rest','predicted_curved_relative_g_slope']] for p in f['predictions']])
 text+='\n### 7.2 New controls, matched sampling and raw observations\n\n'
 text+='There are 81 new PDE runs: the requested gradient and resolution controls, matched flat lapse-only controls, and a crossed gradient/resolution ladder at `Rrho=48` under both BCs. The crossed ladder samples all three gradients at `h=.30,.20,.15`; it identifies mixed `g h²` and `g h⁴` terms that the coarse-only gradient sweep cannot separate from an intercept shift. Before this addition the sampling obeyed `(q−1)(G−1)=0`, with `q=(h/.30)²` and `G=g/(2e-4)`. The additional preparation changes only the discretization and prescribed metric gradient.\n\n'
 text+='All drops use `tau=12`, `Zhalf=Rrho+6`, `dt=h/10`. The finer reference-gradient curved ladder uses `h=.30,.20,.15` at R24/36/48 and adds `.10` at R24. Temporal fits select actual samples at common spacing `Delta tau=.30`, so changing the sample cadence at h=.20 does not change the fit times. They use quadratic CoE fits over `[0,12]`, `[2.1,12]` and `[0,9.9]`. Saved raw observations are emitted before fit-rank exclusions. No new elliptic solve or time step is used when reanalyzing a reused trajectory.\n\n'
 text+=table(['state','metric','BC','Rrho','h','g','origin','raw a/(−g)'],[[c['state'],c['metric'],c['gauss_bc'],c['R'],c['h'],c['g'],c['origin'],c['windows']['0:12']] for c in r['cases']])
 text+='\n### 7.3 Direct gradient slopes and boundary comparison\n\n'
 text+='For the neutral target, y is `a_neutral/(−g)`; for the charged targets it is the matched composition difference. A free linear fit to the three gradients gives the slope below. A quadratic interpolant also reports its derivative at g=0; its three coefficients use exactly three values and carry no statistical error estimate. These are finite-box/grid slopes, compared to the independently derived uniform-field coefficient without forcing agreement.\n\n'
 text+=table(['target','metric','BC','Rrho','h','linear g slope','quadratic g=0 slope','uniform-term prediction','linear minus prediction'],[[x[k] for k in ['target','metric','bc','R','h','slope_per_g','quadratic_g0_slope','predicted_uniform_boundary_slope','slope_minus_prediction']] for x in r['slopes']])
 text+='\nMatched curved-minus-flat slope comparisons isolate the boundary choice:\n\n'
 text+=table(['target','metric','Rrho','h','curved−flat linear slope','quadratic g=0 difference','analytic uniform prediction'],[[x[k] for k in ['target','metric','R','h','curved_minus_flat_slope','quadratic_g0_curved_minus_flat','analytic_uniform_prediction']] for x in r['BC_slope_differences']])
 text+='\n### 7.4 Measured convergence order and fourth-order correction\n\n'
 text+='For each three-level subset, solve `(y1−y2)/(y2−y3)=(h1^p−h2^p)/(h2^p−h3^p)` for p, retaining roots on the reported search interval `[-10,10]` without restricting them near two. Independently fit `y(h)=y0+d2 q+d4 q²`. R24 curved at reference g has four levels and multiple three-level estimates; other listed ladders have three. Exact three-point polynomial fits do not by themselves estimate an error. The joint fits below compare retaining/omitting h⁴ and mixed gradient-grid terms.\n\n'
 text+=table(['target','BC','Rrho','g','h levels','p from each triple','y0 from h²+h⁴','d4 for q²'],[[x['target'],x['bc'],x['R'],x['g'],str([v['h'] for v in x['data']]),str([[v['p'] for v in tri['p_roots']] for tri in x['generalized_Richardson']]),x['h2_h4_fit']['y0'],x['h2_h4_fit']['d4_q2']] for x in r['grid_ladders']])
 text+='\n### 7.5 Separate fixed-g limits and corrected triple limits\n\n'
 text+='The raw fixed-g primary model is `y=a0+c1 x+c2 x²+q(d0+d1 x)+e0 q²`, with `x=24/Rrho`; each BC has its own free a0. The following table compares this limit to the analytic boundary shift at g=2e-4. The subtracted fixed-g value still contains higher-order gradient effects and is not labeled the final zero-gradient limit.\n\n'
 text+=table(['target','BC','fixed-g h→0,R→∞','expanded range','analytic g=2e-4 term','after term subtraction','subtracted range'],[[target,bc,s['primary'].get('intercept'),str(s['expanded_sensitivity_range']),s['analytic_g2_shift'],s['fixed_g_after_uniform_subtraction_primary'],str(s['fixed_g_after_uniform_subtraction_range'])] for target,bs in r['summaries'].items() for bc,z in bs.items() for s in [z['fixed']]])
 text+='\nThe direct triple-limit model adds a free `G(b0+b1 x)+G(bq1 q+bq2 q²)` to the fixed-g spatial model and fits all measured gradients. Its intercept at G=q=x=0 is the numerical triple limit. The independent analytic-subtraction route first subtracts `beta g` from curved data, where beta is the SymPy/B1 coefficient; it then fits `G b1 x+G(bq1 q+bq2 q²)+b00 G²` plus the spatial model. Flat data have no uniform boundary subtraction. The analytic route fixes only that independently derived boundary coefficient, not a desired physical acceleration. Neither route pools the two BC intercepts.\n\n'
 text+='Sensitivity models vary inverse-radius degree 2/3, include/exclude h⁴, allow its additional x dependence where identifiable, vary linear/quadratic g terms and finite-R interactions, and include/exclude mixed gq/gq² and G²q terms. They use all boxes or omit R24/R96, and all three time windows. Only rank-deficient or nonpositive-residual-dof fits are excluded. The expanded range is the union of each admissible intercept ± twice its residual-scaled fit SE. These deterministic sensitivity envelopes are not confidence intervals or rigorous bounds. Complete bases, coefficients, observations, singular values, residuals and exclusions are stored in `round3.fits`.\n\n'
 text+=table(['target','BC','route','triple-limit estimate','primary fit SE','model range','expanded sensitivity range','admissible / excluded'],[[target,bc,route,s['primary'].get('intercept'),s['primary'].get('intercept_SE'),str(s['model_range']),str(s['expanded_sensitivity_range']),f"{s['admissible_fits']} / {s['excluded_fits']}"] for target,bs in r['summaries'].items() for bc,z in bs.items() for route,s in z.items() if route in ['direct','analytic']])
 text+='\nThe crossed grid exists at R48 only: further inverse-radius dependence of mixed gradient/grid coefficients and still higher polynomial terms are not independently measured. The finite weak-gradient domains support empirical extrapolation; they do not establish a uniform limit at arbitrarily large gR. Total CoE/momentum remain the global observables; component dipole motion is not substituted for them.\n\n'
 new=[c for c in r['cases'] if c['origin'].startswith('round3')];maxima={k:max(c['global_summary'][k] for c in new) for k in ['max_H_relative_drift','max_Qp_relative_drift','max_Gauss_density']}
 text+='### 7.6 Conservation, preservation and review stop\n\n'
 text+=table(['quantity','maximum over new runs'],[[k,v] for k,v in maxima.items()])
 text+='\nThe PDE source, parent and material parameters are unchanged. All 110 prior records and raw outputs are preserved verbatim; original current-view artifacts replaced by this revision have explicit `(path, SHA-256)` historical resolutions. Every new CAS/PDE/analysis/plot/field-archive job uses the 2 GiB pooled guard, zero swap and no deadlines. The manifest records both sampled memory peaks and kernel HWM. All 880 B1 hashes and current/historical B2 hashes are checked at packaging. The updated figure was visually inspected; Panel H uses open charged circles and filled high-EM diamonds to expose overlapping curves.\n\n'
 text+='![Round-3 gradient, resolution and extrapolation figure](figures/path_b_stage2_b2.png)\n\nThe gravity input remains supplied: these controls do not derive G_ind or two-mouth Newtonian attraction. **STOP uncommitted against `'+BASE+'` for orchestrator audit and fresh independent Claude Opus Round 3 review.** No preregistration read, commit, push or completed-run replay.\n'
 Path(cfg['methods']).write_text(old+text)
 short='# Path B Stage B2 — targeted Round-3 revision\n\n**Author revision; independent Round 3 review pending.** Base: `'+BASE+'`. The user-reported Round-2 verdict was **`REVISE`**. All 110 prior run records/raw outputs are preserved; the stationary B2-A/B/C stack and PDE evolution source are untouched.\n\n'
 short+='The exact exterior contains the second-order term `−(kg)² C z/4`, giving an R-independent uniform field `+(kg)² C/4`. Consequently curved_exact carries the analytic relative-acceleration shift `−(k/2)² g alpha Qnet²/(4 pi Erest)`. The Round-2 fixed-g common-intercept estimate is superseded. Current estimates fit each BC separately.\n\n'
 short+='The revision adds 81 guarded PDE runs: the requested gradient/resolution ladders, matched lapse controls, and crossed gradients with three grid levels at R48 to identify mixed gradient/grid corrections. Measured orders, h⁴ coefficients, direct g slopes and comparisons to the symbolic coefficient are tabulated in the methods. All fits use saved trajectories; no prior run was replayed.\n\n'
 short+='The zero-gradient, continuum, infinite-domain composition differences below use curved_exact. The methods also give independent flat-BC estimates and the neutral acceleration control. No physical intercept is imposed.\n\n'
 short+=table(['composition','route','triple-limit estimate','expanded sensitivity range'],[[target,route,r['summaries'][target]['curved_exact'][route]['primary'].get('intercept'),str(r['summaries'][target]['curved_exact'][route]['expanded_sensitivity_range'])] for target in ['charged_minus_neutral','high_em_minus_neutral'] for route in ['direct','analytic']])
 short+='\nThe ranges include model, box, time-window, measured grid/h⁴ and mixed-gradient/grid sensitivity plus residual fit uncertainty. They are conditional numerical sensitivity envelopes, not statistical confidence intervals or rigorous error bounds. Further inverse-radius dependence of the mixed terms remains outside the crossed design.\n\n'
 short+='New-run conservation maxima: '+', '.join(k+'='+str(v) for k,v in maxima.items())+'.\n\n'
 short+='Read [methods](path_b_stage2_b2_methods.md), [figure](figures/path_b_stage2_b2.png), and `research/pde_ledger_v3/_measurements/path_b_stage2_b2.json`. The revised figure shows gradient slopes and separate-BC triple limits; Panel H distinguishes the overlapping compositions. This tests the prescribed covariant parent/background and does not derive G_ind or a force between mouths. **STOP uncommitted for orchestrator audit and fresh independent Claude Opus Round 3 review.**\n'
 Path(cfg['findings']).write_text(short);figure(d,f,cfg['figure'])
 result={'base_commit':BASE,'findings':cfg['findings'],'methods':cfg['methods'],'figure':cfg['figure'],'new_PDE_runs':len(new),'conservation_maxima':maxima,'physics_target_assertions':0,
  'limit_summary':{target:{bc:{route:compact(z[route]) for route in ['direct','analytic']} for bc,z in bs.items()} for target,bs in r['summaries'].items()}}
 emit(args.output,result);print(json.dumps(result,default=encode),flush=True)
if __name__=='__main__':main()
