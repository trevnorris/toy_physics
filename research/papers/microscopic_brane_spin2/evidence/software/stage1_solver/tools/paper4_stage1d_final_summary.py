#!/usr/bin/env python3
"""Final saved-data figure and compact tables for the authorized D1 continuation."""
import argparse,json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--input',type=Path,required=True);ap.add_argument('--output',type=Path,required=True)
    args=ap.parse_args();cfg=json.loads(args.input.read_text())
    cl=json.loads(Path(cfg['classical']).read_text());loops=json.loads(Path(cfg['loops']).read_text());checks=json.loads(Path(cfg['checks']).read_text())
    rows=[row for row in loops['numerics'] if row['radial_order']==128]
    fig,axes=plt.subplots(2,2,figsize=(12,8),layout='constrained');a,b,c,d=axes.flat
    for power in [1,4]:
      for na in [0.5,-0.5]:
        subset=sorted([r for r in cl['ray_ODE'] if r['power']==power and r['n_a']==na and r['extent']==800],key=lambda x:x['A'])
        a.plot([r['A'] for r in subset],[100*(r['ratio']-1) for r in subset],marker='o',label=f'v² ∝ r⁻{power}; n = {na:+.1f}')
    a.set(xlabel='Flow amplitude A (b = cs0 = ca0 = 1)',ylabel='Ray angle / leading result − 1 (%)',title='Ray ODEs approach the weak-flow result');a.legend(fontsize=8)
    colors={'A':'tab:blue','B':'tab:orange','C':'tab:green'}
    for case in ['A','B','C']:
        subset=sorted([r for r in rows if r['case']==case and r['kappa_reference_units']==1],key=lambda x:x['Q'])
        for sector,style in [('W','-'),('psi','--')]:
            b.loglog([r['Q'] for r in subset],[-r['coefficients_per_eps_loop'][sector]['delta_c_over_c'] for r in subset],style,marker='o' if sector=='W' else 'x',color=colors[case],label=f'{case}: {sector}')
    b.set(xlabel='Q / ΛQ',ylabel='−(δc / c) / εloop',title='Cutoff-dependent speed shifts; G = 0 sector');b.legend(fontsize=8,ncol=2)
    subset=sorted([r for r in rows if r['case']=='B' and r['kappa_reference_units']==1],key=lambda x:x['Q'])
    c.loglog([r['Q'] for r in subset],[r['coefficients_per_eps_loop']['difference_W_minus_psi'] for r in subset],'o-',color='tab:orange')
    c.set(xlabel='Q / ΛQ',ylabel='(δcW / cW − δcψ / cψ) / εloop',title='Density coupling splits the two speeds (Case B)')
    c.text(.03,.93,'Cases A and C: zero difference in this calculation',transform=c.transAxes,fontsize=9,va='top')
    core=cl['weak_ray_derivation']['formal_core_diagnostic']
    d.loglog([r['formal_lower_cutoff'] for r in core],[-r['delta'] for r in core],'o-',color='firebrick')
    d.set(xlabel='Formal lower integration radius a / ξQ',ylabel='−δρ / ρ0 at r / ξQ = 4',title='Point-drain quantum-pressure core divergence')
    d.text(.03,.07,'Diagnostic cutoff only; no physical core assigned',transform=d.transAxes,fontsize=9)
    for ax in axes.flat:ax.grid(alpha=.2)
    fig.suptitle('D1: fixed parent, authorized invariant G = div Π = 0 optical sector',fontsize=14)
    fig.savefig(cfg['figure'],dpi=170);plt.close(fig)
    result={'base_commit':cfg['base_commit'],'figure':cfg['figure'],'loop_table':rows,
        'ray_checks':checks['convergence']['ray_strength_checks'],
        'maximum_ray_H_drift':checks['convergence']['maximum_ray_H_drift'],
        'maximum_loop_refinement_change':checks['convergence']['maximum_loop_coefficient_refinement_change'],
        'maximum_residue_direct_difference':checks['convergence']['maximum_residue_direct_difference'],
        'scope':'Saved-data reduction only. Earlier foundations/partial-summary outputs and original figure retained. No physics targets used as guards.'}
    args.output.write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result),flush=True)
    if not all(np.isfinite(row['coefficients_per_eps_loop']['W']['delta_c_over_c']) for row in rows):
        raise RuntimeError('Nonfinite plotted quantity; raw output emitted.')

if __name__=='__main__':main()
