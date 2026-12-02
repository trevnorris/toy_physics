#!/usr/bin/env python3
"""Saved-data reductions and summary figure; no replay of the parent calculations."""
import argparse,json,hashlib
from pathlib import Path
import numpy as np
import sympy as s
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

def expression(text,values):
    e=s.sympify(text);return e.subs({v:values[str(v)] for v in e.free_symbols if str(v) in values})
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--input',type=Path,required=True);ap.add_argument('--output',type=Path,required=True)
    args=ap.parse_args();cfg=json.loads(args.input.read_text());data={name:json.loads(Path(path).read_text()) for name,path in cfg['measurements'].items()}
    out={'base_commit':cfg['base_commit'],'input_sha256':{p:hashlib.sha256(Path(p).read_bytes()).hexdigest() for p in cfg['measurements'].values()}}
    tensor=data['tensor'];static=data['static'];found=data['foundations'];special=data['special']
    out['dimensional_check_count']=len(found['dimensions']['residuals'])+len(found['dimensions']['kinematic_residuals'])
    out['dimension_residuals']=found['dimensions']['residuals'];out['kinematic_residuals']=found['dimensions']['kinematic_residuals']
    out['largest_Hessian_FD_error']=max(row['max_hessian_error'] for row in tensor['checks']['finite_differences'])
    out['largest_rotation_error']=max(row['rotated_H_error'] for row in tensor['checks']['rotations'])
    out['static_integral_max_abs_errors']={kind:max(abs(row['difference']) for row in static['checks'] if row['kind']==kind) for kind in ['C1_IR_Fourier','C2_Yukawa_Fourier']}
    out['boost_series_errors']=[row for row in static['checks'] if row['kind']=='off_axis_boost']
    out['boost_error_halving_ratios']=[out['boost_series_errors'][i]['difference']/out['boost_series_errors'][i+1]['difference'] for i in range(2)]
    out['static_FD_max_residual']=max(abs(x) for row in special['checks'] for x in row['gradient_residual'])
    out['time_gauge_pair_difference']=special['time_gauge_locus_pair']['difference']
    args.output.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out),flush=True)
    plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False})
    fig,axs=plt.subplots(2,3,figsize=(14,8),layout='constrained');ks=np.geomspace(.03,4,180)
    val1={'rho_E':1,'K_B':1,'gamma_B':.2,'lambda_E':.1,'K_R':.1,'K_Ric':.2}
    for name,label in [('tensor_doublet','helicity ±2'),('vector_doublet','helicity ±1'),('scalar','helicity 0')]:
        ex=expression(tensor['helicity']['C1_modes'][name]['omega2'][0],val1);var=next(iter(ex.free_symbols));f=s.lambdify(var,ex,'numpy')
        axs[0,0].loglog(ks,np.sqrt(f(ks)),label=label)
    axs[0,0].set(title='C1: five generic modes',xlabel='k',ylabel='ω');axs[0,0].legend()
    val2={'M_eff2':1,'c_2':1,'Lambda_HL':1,'lambda_HL':1.4,'alpha_HL':.7,'beta_1':.05,'beta_2':.1}
    for name,label in [('tensor_doublet','helicity ±2'),('scalar','helicity 0')]:
        ex=expression(tensor['helicity']['C2_modes'][name]['omega2'][0],val2);f=s.lambdify(next(iter(ex.free_symbols)),ex,'numpy')
        axs[0,1].loglog(ks,np.sqrt(f(ks)),label=label)
    axs[0,1].set(title='C2: tensor plus generic scalar',xlabel='k',ylabel='ω');axs[0,1].legend()
    rr=np.linspace(.5,8,150)
    for cutoff in [.01,.04]:
        ex=expression(static['C1_static']['G4_IR_regulated'],{'k_min':cutoff});f=s.lambdify(next(iter(ex.free_symbols)),ex,['scipy','numpy'])
        axs[0,2].plot(rr,f(rr),label=f'k_min={cutoff}')
    axs[0,2].set(title='C1 monopole: IR constant retained',xlabel='separation r',ylabel='regulated Green function');axs[0,2].legend()
    x=np.linspace(.05,6,200);alpha=.7
    # These curves are evaluated from the saved static response, normalized to its 1/r tail.
    nr=expression(static['C2_static']['lapse_per_source_energy_r'],{'M_eff2':1,'c_2':1,'alpha_HL':alpha,'b_curv':(2-alpha)/alpha})
    hr=expression(static['C2_static']['isotropic_h_per_source_energy_r'],{'M_eff2':1,'c_2':1,'alpha_HL':alpha,'b_curv':(2-alpha)/alpha})
    nf=s.lambdify(next(iter(nr.free_symbols)),nr,'numpy');hf=s.lambdify(next(iter(hr.free_symbols)),hr,'numpy')
    tail=-1/(8*np.pi*(2-alpha)*x)
    axs[1,0].plot(x,nf(x)/tail,label='lapse / Newtonian tail');axs[1,0].plot(x,hf(x)/(-2*tail),label='spatial strain / tail');axs[1,0].axhline(0,color='gray',lw=.7)
    axs[1,0].set(title='C2 finite-curvature static response',xlabel='r / Yukawa length',ylabel='normalized response');axs[1,0].legend(fontsize=8)
    lambdas=np.linspace(1.08,2.8,180)
    for key,label in [('relative_position_w2','w² coefficient'),('relative_position_w_dot_rhat_squared','(w·r̂)² coefficient')]:
        ex=expression(static['boosted_pair'][key],{'c_2':1,'c_m':1,'alpha_HL':.7});f=s.lambdify(next(iter(ex.free_symbols)),ex,'numpy')
        axs[1,1].plot(lambdas,f(lambdas),label=label)
    axs[1,1].set(title='C2 co-moving pair: free parameters',xlabel='λ_HL (α_HL=0.7)',ylabel='relative velocity coefficients');axs[1,1].legend(fontsize=8)
    rows=out['boost_series_errors'];axs[1,2].loglog([q['speed'] for q in rows],[abs(q['difference']) for q in rows],'o-',label='off-axis full solve − O(w²)')
    axs[1,2].set(title='Independent boosted-source check',xlabel='speed parameter',ylabel='absolute truncation difference');axs[1,2].legend(fontsize=8)
    fig.suptitle('Paper 4 Stage 1C · fixed C1/C2 parents · conditional linear calculations',fontsize=15)
    fig.savefig(cfg['figure'],dpi=170);plt.close(fig)
    out['figure']=cfg['figure'];out['figure_sha256']=hashlib.sha256(Path(cfg['figure']).read_bytes()).hexdigest()
    out['scope']='Fixed local actions only; no microscopic emergence, nonlinear completion, parameter locking, vacuum cancellation or new sector is inferred.'
    args.output.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out),flush=True)
    if not np.isfinite(out['largest_Hessian_FD_error']):raise RuntimeError('Nonfinite saved-data reduction; raw emitted.')

if __name__=='__main__':main()
