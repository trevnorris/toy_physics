"""Summaries and comparison plot for explicit-input rim pair data."""
import argparse,json
from pathlib import Path
import numpy as np
import sympy as sp
import mpmath as mp
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ap=argparse.ArgumentParser();ap.add_argument('--input',type=Path,required=True);ap.add_argument('--output',type=Path,required=True);a=ap.parse_args();a.output.mkdir(parents=True,exist_ok=True)
raw=json.loads(a.input.read_text())
def flatten(x):
    if isinstance(x,dict):return x['float'] if set(x)=={'float','decimal'} else {k:flatten(v) for k,v in x.items()}
    if isinstance(x,list):return [flatten(v) for v in x]
    return x
data=flatten(raw);pairs=[r for r in data['rows'] if r['test']=='pair'];rows=[]
def emit(**r):rows.append(r);print(json.dumps(r),flush=True)
relaxed=[r for r in pairs if r['preparation']=='relaxed']
emit(test='numerical_diagnostics',relaxed_state_records=len(relaxed),minimum_hessian_eigenvalue=min(r['hessian_eigen_min'] for r in relaxed),maximum_abs_gradient=max(max(abs(r['gradient1']),abs(r['gradient2'])) for r in relaxed),maximum_image_tail=max(r['image_tail'] for r in pairs),maximum_equal_series_difference=max(abs(r['equal_series_difference']) for r in pairs if r['equal_series_difference'] is not None),nonpositive_hessian_records=sum(r['hessian_eigen_min']<=0 for r in relaxed))
for r in relaxed:
    p,q=r['R10'],r['R20'];h=1/(1+r['sigma']);mu=r['mu'];d=r['d'];lead=2*p*q/(p+q)*(h-1+1/mu)
    second=p*q*((5*h*h-7*h+2)/2-(1-h)/mu)
    if d==160*(p+q) or (r['family']=='equal' and d in (8.,80.,160.)):
        emit(test='far_or_representative',family=r['family'],alpha=r['alpha'],sigma=r['sigma'],R10=p,R20=q,d=d,R1=r['R1'],R2=r['R2'],intake_fraction=r['intake_fraction'],binding_fraction=r['binding_mass_fraction'],weighted_mass_fraction=r['mass_weighted_change'],newtonian_fraction=r['newtonian_mass_fraction'],residual=r['intake_minus_binding'],predicted_leading_residual_coefficient=lead,measured_second_after_leading=(r['intake_minus_binding']-lead/d)*d*d,predicted_second_residual_coefficient=second,normalized_residual_d2=r['intake_minus_binding']*d*d/(p*q),compactness=r['compactness1'],G_eff=r['G_eff'])
mp.mp.dps=45;reference_mu=mp.mpf(3);rho=mp.mpf(raw['config']['rho_3']);delta=mp.mpf(raw['config']['delta_phi'])
for r in data['rows']:
    if r['test']=='matched_equal_speed':
        mu=mp.mpf(str(sp.N(sp.sympify(r['mu_exact']),45)));g=1/(mp.pi*rho*delta**2*mu**2)
        emit(test='matched_gravity_normalization',alpha=r['alpha'],sigma=r['sigma_decimal'],mu=str(mu),G_eff=str(g),G_over_unit_flow_matched=str((reference_mu/mu)**2),compactness=r['compactness_decimal'],status='matched, not independently predicted')
fig,ax=plt.subplots(1,2,figsize=(11,4.6),layout='constrained')
for sig in (0.,.25,.5,1.,2.):
    z=sorted([r for r in relaxed if r['family']=='equal' and r['alpha']==1 and r['sigma']==sig],key=lambda r:r['d'])
    ax[0].semilogx([1/r['d'] for r in z],[r['intake_minus_binding']*r['d'] for r in z],'o-',label=f'S_len/a={sig:g}')
ax[0].axhline(0,color='black',lw=.7);ax[0].set(xlabel='Isolated radius / separation',ylabel='(Intake fraction − binding fraction) / x',title='Rim tuning cancels the leading term');ax[0].legend(fontsize=8)
for p,q in ((1.,1.),(1.,4.),(1.,10.)):
    z=sorted([r for r in relaxed if r['alpha']==1 and r['sigma']==.5 and r['R10']==p and r['R20']==q],key=lambda r:r['d'])
    ax[1].semilogx([(p+q)/r['d'] for r in z],[r['intake_minus_binding']*r['d']**2/(p*q) for r in z],'o-',label=f'R_10:R_20 = 1:{q:g}')
h=1/(1+.5);ax[1].axhline(-1.5*h*(1-h),color='black',ls='--',label='Derived second-order limit')
ax[1].set(xlabel='Sum of isolated radii / separation',ylabel='d² (intake fraction − binding fraction) / (R_10 R_20)',title='A residual remains at second order');ax[1].legend(fontsize=8)
fig.savefig(a.output/'rim_pair_binding_0pn.png',dpi=160)
(a.output/'summary.json').write_text(json.dumps({'rows':rows},indent=2)+'\n')
