#!/usr/bin/env python3
"""Render the saved D1 foundations results without replaying the derivation."""
import argparse
import json
from pathlib import Path
import numpy as np
import sympy as s
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def main():
    p=argparse.ArgumentParser();p.add_argument('--input',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    args=p.parse_args();cfg=json.loads(args.input.read_text());data=json.loads(Path(cfg['measurement']).read_text())
    spectrum=data['quadratic_spectrum'];k=s.Symbol('k');q=np.linspace(0,2,300)
    subs={s.Symbol(name):value for name,value in cfg['display_parameters'].items()}
    def curve(expr,overrides=None):
        expr=s.sympify(expr).subs({**subs,**(overrides or {})})
        value=np.asarray(s.lambdify(k,expr,'numpy')(q))+np.zeros_like(q)
        return np.sqrt(value)
    phonon=curve(spectrum['rho_phi_poles'][0]);acoustic=curve(spectrum['rho_phi_poles'][0],{s.Symbol('kappa_Q'):0})
    transverse=curve(spectrum['W_transverse_poles'][0]);matter=curve(spectrum['psi_poles'][0])
    z=s.Symbol('z');phase=np.linspace(0,2*np.pi,300)
    pure=s.sympify(data['gauge']['test_L_W']).subs({k:1,s.Symbol('muEM0'):1})
    energy=np.asarray(s.lambdify(z,pure,'numpy')(phase))
    fig,ax=plt.subplots(1,2,figsize=(11.6,4.8),layout='constrained')
    ax[0].plot(q,phonon,label='Phonon: quantum pressure');ax[0].plot(q,acoustic,'--',label='Phonon: zero quantum pressure')
    ax[0].plot(q,transverse,label='Two transverse W modes');ax[0].plot(q,matter,label='Massive scalar')
    ax[0].axhline(0,color='black',lw=2,label='Longitudinal W: zero stiffness')
    ax[0].set(xlabel='k (display units)',ylabel='ω (display units)',title='Unprojected parent spectrum');ax[0].legend(fontsize=8)
    ax[1].plot(phase,energy,color='firebrick');ax[1].set(xlabel='k z',ylabel='L_W / (μ_EM,0 k²)',title='Pure gradient χ = t cos(kz) changes the action')
    ax[1].text(.5,.94,'Curl W = 0; positive kinetic term remains',transform=ax[1].transAxes,ha='center',va='top',fontsize=10)
    for a in ax:a.grid(alpha=.2)
    fig.suptitle('D1 foundations only — transverse loop prescription unresolved',fontsize=13)
    figure=Path(cfg['figure']);figure.parent.mkdir(parents=True,exist_ok=True);fig.savefig(figure,dpi=160);plt.close(fig)
    result={'base_commit':data['base_commit'],'input_measurement':cfg['measurement'],'figure':str(figure),
        'scope':'Saved-data illustration only; no loop calculation or prior run replay.',
        'display_parameters':cfg['display_parameters'],'k':q.tolist(),'phonon_omega':phonon.tolist(),
        'transverse_omega':transverse.tolist(),'matter_omega':matter.tolist(),
        'gauge_phase':phase.tolist(),'pure_gradient_kinetic_density':energy.tolist(),
        'generic_k_rotation_residual':spectrum['axial_rotation_max_absolute_residual']}
    args.output.write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result),flush=True)
    if not all(np.isfinite(a).all() for a in [phonon,acoustic,transverse,matter,energy]):
        raise RuntimeError('Nonfinite saved-data rendering values; raw values emitted.')


if __name__=='__main__':main()
