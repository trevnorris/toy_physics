#!/usr/bin/env python3
"""Reduce saved Stage 1E data and render the final scientific summary."""
import argparse,json
from pathlib import Path
import sympy as s
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.special import sici
from paper4_stage1e_foundations import enc

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--input',type=Path,required=True);ap.add_argument('--output',type=Path,required=True);a=ap.parse_args();cfg=json.loads(a.input.read_text());d={k:json.loads(Path(p).read_text()) for k,p in cfg['measurements'].items()};out={'base_commit':cfg['base_commit'],'status':'AUTHORIZED_COVER_CONTINUATION_COMPLETE_PENDING_REVIEW'}
    def emit(k,v):
        out[k]=enc(v);a.output.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,sort_keys=True),flush=True)
    # Dependency-linked bundle coefficient derivation from the saved curved spectral result.
    bg=d['heat']['curved_background_inverse_problem']['backgrounds'][0];a1=s.sympify(bg['scalar_a1'])/s.sympify(bg['R']);tt,E,R=s.symbols('t E R');ex=s.series((1+tt*a1*R)*s.exp(-tt*E),tt,0,3).removeO()
    emit('bundle_coefficient_dependency',{'input_background':bg['name'],'a1_over_R_from_saved_spectrum':a1,'constant_potential_product':ex,'E_squared_weight':s.expand(ex).coeff(tt,2).coeff(E,2),'R_E_weight':s.expand(ex).coeff(tt,2).coeff(R,1).coeff(E,1)})
    all_dims={**d['foundation']['dimensions']['rows'],**d['junction']['supplemental_dimensions']['rows']}
    def residual_flat(x):
        if isinstance(x,list):return sum((residual_flat(z) for z in x),[])
        return [s.sympify(x)]
    dimensions={k:residual_flat(v['residual']) for k,v in all_dims.items()}
    emit('dimensions',{'count':len(dimensions),'raw_residuals':dimensions,'density_energy_and_scale_targets_separate':True})
    dr=d['brane']['DGP_response']['quadratures'];rs=d['brane']['RS_response']['quadratures'];rays=d['probe']['bouncing_ray_checks'];hc=d['checks']['Hessian_independent_checks']['numeric_rows']
    ward=[str(z['sum']) for z in d['checks']['cubic_four_direction_checks']]
    photon=d['probe']['minimal_field_parents']['photon_two_polarization_frequency_shift_residual']
    emit('numerical_comparisons',{'DGP_max_transform_absolute_difference':max(abs(r['F_quadrature']-r['F_CiSi']) for r in dr),'RS_rows':rs,'Hessian_finite_difference_rows':hc,'cubic_Ward_residuals':ward,'photon_degeneracy_residual':photon,'ray_rows':rays,'max_ray_Hamiltonian_error':max(r['max_ray_Hamiltonian_error'] for r in rays),'preflight_replays':0})
    # Parameter-domain examples are evaluated from saved symbolic expressions.
    gp=s.sympify(d['probe']['virial_parent']['gamma_opt']);ge=s.sympify(d['probe']['virial_parent']['gamma_eff']);eta=s.sympify(d['probe']['virial_parent']['eta_clock'])
    examples=[]
    for pp,qq,ss,ff in [(1,1,0,0),(1,1,0,.1),(2,1,.25,0),(2,1,.25,.1)]:
        sub={v:{'p':pp,'q':qq,'s':ss,'f':ff}[str(v)] for v in gp.free_symbols|ge.free_symbols|eta.free_symbols}
        examples.append({'p':pp,'q':qq,'s':ss,'f':ff,'gamma_opt':float(gp.subs(sub)),'gamma_eff':float(ge.subs(sub)),'eta_clock':float(eta.subs(sub))})
    emit('probe_examples',examples)
    emit('coverage_and_limits',cfg['coverage_and_limits'])
    fig,ax=plt.subplots(2,3,figsize=(14,8.4),layout='constrained')
    xx=np.logspace(-2,2,300);si,ci=sici(xx);F=2/np.pi*(np.sin(xx)*ci+np.cos(xx)*(np.pi/2-si))
    ax[0,0].loglog(xx,F/xx,color='#147d92',label='DGP exact linear kernel')
    ax[0,0].scatter([r['r_over_rc'] for r in dr],[r['F_quadrature']/r['r_over_rc'] for r in dr],s=25,color='#d36c37',label='Fourier quadrature')
    ax[0,0].set(xlabel=r'$r/r_c$',ylabel=r'$F(r/r_c)/(r/r_c)$',title=r'Flat bulk: $1/r$ to $1/r^2$, $\Psi/\Phi=1/2$');ax[0,0].legend(fontsize=8)
    kr=np.array([r['kr'] for r in rs]);ax[0,1].loglog(kr,[r['delta_Phi'] for r in rs],'o-',label=r'Exact $\delta\Phi$');ax[0,1].loglog(kr,[r['delta_Psi'] for r in rs],'s-',label=r'Exact $\delta\Psi$');ax[0,1].loglog(kr,2/(3*kr**2),'--',color='gray',label=r'Leading $2/[3(kr)^2]$')
    ax[0,1].set(xlabel=r'$k_w r$',ylabel='Fractional KK correction',title='Warped single brane: tensor limit');ax[0,1].legend(fontsize=8)
    strength=s.sympify(d['brane']['radion_from_parent']['scalar_relative_strength']);expr=strength.args[0][0] if isinstance(strength,s.Piecewise) else strength
    hh=s.symbols('h');expr=expr.replace(lambda z:isinstance(z,s.Function) and z.func.__name__=='d',lambda z:hh);expr=expr.subs({v:1 for v in expr.free_symbols if str(v)=='k_w'});fun=s.lambdify(hh,expr,'numpy');xs=np.linspace(0,5,200);f=fun(xs)
    ax[0,2].plot(xs,(1-f)/(1+f),color='#775aa6');ax[0,2].axhline(1,ls='--',color='gray',lw=1);ax[0,2].set(xlabel=r'$k_w H_5$',ylabel=r'$\Psi/\Phi$',title='Two faces: massless radion contribution',ylim=(.46,1.025))
    weights=[float(s.sympify(x)) for x in d['checks']['proper_time_thresholds_and_population_tests']['W_weight_derivatives']]
    ax[1,0].bar(['real scalar','Dirac','Maxwell'],weights,color=['#147d92','#775aa6','#d36c37']);ax[1,0].set(ylabel=r'$a_2$ coefficient of $C^2$',title='Induced local curvature action')
    ax[1,0].text(.03,.92,r'$m_2^2=-A/(2c_W)$; residue $-2/A$'+'\nLocal truncation; not a full UV spectrum.',transform=ax[1,0].transAxes,va='top',fontsize=9)
    cav=d['probe']['rigid_coordinate_cavities'];groups=[('Scalar +','scalar_plus_fractional_eigenvalues'),('Scalar ×','scalar_cross_fractional_eigenvalues'),('Maxwell +','Maxwell_plus_fractional_eigenvalues'),('Maxwell ×','Maxwell_cross_fractional_eigenvalues')]
    for i,(label,key) in enumerate(groups):
        for value,mult in cav[key].items():ax[1,1].scatter(i,float(s.sympify(value)),s=35*int(mult),color='#147d92' if i<2 else '#d36c37')
    ax[1,1].axhline(0,lw=.7,color='gray');ax[1,1].set(xticks=range(4),xticklabels=[g[0] for g in groups],ylabel=r'$(\delta\omega/\omega)/h$',title='Rigid cubic cavity: TT mode splitting');ax[1,1].tick_params(axis='x',labelsize=8)
    for pp,label,marker in [(1,'p=q=1, s=0','o'),(2,'p=2, q=1, s=1/4','s')]:
        rows=[r for r in rays if r['p']==pp];ax[1,2].loglog([r['gradient'] for r in rows],[abs(r['ratio']-1) for r in rows],marker+'-',label=label)
    ax[1,2].set(xlabel=r'Gradient $gR/c$',ylabel='Relative force-comparison deviation',title='Bouncing-ray impulse vs. energy gradient');ax[1,2].legend(fontsize=8)
    for z in ax.flat:z.grid(alpha=.2)
    fig.suptitle('Stage 1E — fixed relativistic parents; conditional calculations, review pending',fontsize=14)
    fig.savefig(cfg['figure'],dpi=180);plt.close(fig)
if __name__=='__main__':main()
