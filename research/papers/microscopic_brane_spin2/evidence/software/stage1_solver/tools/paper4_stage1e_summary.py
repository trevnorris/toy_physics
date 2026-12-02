#!/usr/bin/env python3
"""Plot saved preflight observations; no scientific replay."""
import argparse,json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--input',required=True,type=Path);ap.add_argument('--output',required=True,type=Path);a=ap.parse_args();cfg=json.loads(a.input.read_text())
    f=json.loads(Path(cfg['foundations']).read_text());b=json.loads(Path(cfg['boundary']).read_text());r=b['numeric_rows']
    residuals={name:[float(v[0]) for v in row['residual']] for name,row in f['dimensions']['rows'].items()}
    out={'base_commit':cfg['base_commit'],'status':'PREFLIGHT_BOUNDARY_DEFINITION_PENDING','dimension_rows':len(residuals),'dimension_residuals':residuals,'boundary_numeric_rows':r,'figure':cfg['figure'],'q_fixed_mu_loop_response':f['E2_q_variation']['d_rho_fixed_mu_d_loopshift'],'scope':'Two preflight calculations only; E1 responses, E2 heat kernel/spectrum and cavity dynamics not completed.'}
    a.output.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,sort_keys=True),flush=True)
    fig,ax=plt.subplots(1,2,figsize=(10.8,4.2),layout='constrained')
    e=np.array([x['epsilon'] for x in r]);iv=[x['central_difference_interval'] for x in r];cv=[abs(x['central_difference_cover']) for x in r]
    ax[0].semilogx(e,iv,'o-',color='#b94d35',label='Literal interval, finite difference')
    ax[0].axhline(16*np.pi,color='black',ls='--',lw=1,label=r'Derived $16\pi A_5/H$ ($A_5=H=1$)')
    ax[0].set(xlabel=r'Variation amplitude $\epsilon$',ylabel=r'$[S(+\epsilon)-S(-\epsilon)]/(2\epsilon)$',title='Nonzero interval boundary variation')
    ax[0].ticklabel_format(axis='y',style='plain',useOffset=False);ax[0].legend(fontsize=8)
    ax[1].loglog(e,cv,'o-',color='#227c9d',label='Mirrored cover + curvature jumps')
    ax[1].set(xlabel=r'Variation amplitude $\epsilon$',ylabel='Absolute finite-difference first variation',title='Covering-space result approaches zero')
    ax[1].text(.05,.76,r'Exact symbolic derivative: $0$'+'\nCentral-difference error is quadratic.',transform=ax[1].transAxes,fontsize=9)
    ax[1].legend(fontsize=8,loc='lower right')
    for z in ax:z.grid(alpha=.2)
    fig.suptitle('Stage 1E boundary preflight — no boundary prescription selected',fontsize=12)
    fig.savefig(cfg['figure'],dpi=180);plt.close(fig)
if __name__=='__main__':main()
