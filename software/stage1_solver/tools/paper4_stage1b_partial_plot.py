#!/usr/bin/env python3
"""Plot only the saved, completed B1 symbolic results and explicit missing items."""
import argparse, json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def main():
    ap=argparse.ArgumentParser();ap.add_argument('--input',type=Path,required=True);ap.add_argument('--output',type=Path,required=True)
    args=ap.parse_args();cfg=json.loads(args.input.read_text())
    f=json.loads(Path(cfg['foundations']).read_text());g=json.loads(Path(cfg['covariant']).read_text());q=json.loads(Path(cfg['sqed_symbolic']).read_text())
    raw={'vacuum_rank':f['four_form']['time_hessian_rank'],'degenerate_rank':f['four_form']['rank_degenerate'],
         'curvature_coefficient':g['heat_kernel']['curvature_coefficient'],
         'azimuth_residuals':[q['azimuth']['two_polarization_cubic_square_residual'],q['azimuth']['two_polarization_quartic_residual']],
         'numerical_tables_present':'numerical' in q}
    print(json.dumps(raw,sort_keys=True),flush=True)
    fig,axes=plt.subplots(1,3,figsize=(12,4.4));fig.patch.set_facecolor('#f5f7fa')
    texts=[
      ('Four-form variation',f"Generic / degenerate Hessian rank: {raw['vacuum_rank']} / {raw['degenerate_rank']}\n\n"+r'$\rho_{\rm grav}=\varepsilon-q\varepsilon^{\prime}$'+ '\n\n'+r'$\partial_\mu\varepsilon^{\prime}(q)=0$'+'\n\nFixed chemical constant:\nconstant loop shift remains.\nNo local propagating four-form mode.'),
      ('Covariant induced baseline','Heat-kernel curvature coefficient: '+raw['curvature_coefficient']+'\n\n'+r'$G_{\rm ind}=12\pi c^3/(N_s\hbar\Lambda^2)$'+'\n\nProper-time regulator specified.\nTen-component derivative Hessian\nannihilates gauge directions.\n\nVacuum tadpole remains separate.'),
      ('SQED / remaining work','Azimuth vs. two polarizations:\nvertex residuals '+str(raw['azimuth_residuals'])+'\n\nNumerical table: NOT SAVED\nFinal JSON serialization failed.\n\nDispersive metric block: NOT RUN\nBoth normalized u choices pending.\nNo speed-shift claim.')]
    for ax,(title,body) in zip(axes,texts):
        ax.set_facecolor('white');ax.set_xticks([]);ax.set_yticks([])
        for spine in ax.spines.values():spine.set_color('#d8dfe8')
        ax.text(.06,.94,title,transform=ax.transAxes,va='top',fontsize=13,fontweight='bold',color='#193a5e')
        ax.text(.06,.82,body,transform=ax.transAxes,va='top',fontsize=10.5,linespacing=1.65)
    fig.suptitle('B1 partial evidence — stopped at serialization failure; unreviewed',fontsize=14,fontweight='bold',y=.98)
    fig.text(.5,.025,'Base 3d680d19 • no physical-action patches • original failed attempts preserved • not a completed B1 package',ha='center',fontsize=9,color='#555555')
    fig.tight_layout(rect=(0,.07,1,.93));fig.savefig(args.output,dpi=180);plt.close(fig)


if __name__=='__main__':main()
