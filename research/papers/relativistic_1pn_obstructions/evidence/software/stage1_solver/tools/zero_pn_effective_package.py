"""Preserve completed runs and plot measured quantities; never launch physics work."""
import argparse,hashlib,json,platform
from pathlib import Path
import numpy as np
import scipy,sympy
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def main():
    p=argparse.ArgumentParser();p.add_argument('--input',type=Path,required=True);p.add_argument('--output',type=Path,required=True);p.add_argument('--figure-output',type=Path,required=True);a=p.parse_args();cfg=json.loads(a.input.read_text())
    runs=[]
    for spec in cfg['runs']:
        folder=Path(spec['log_directory']);result=json.loads((folder/'result.json').read_text());inv=json.loads((folder/'invocation.json').read_text());out=json.loads((folder/'outcome.json').read_text());limits=json.loads((folder/'effective-limits.json').read_text())
        runs.append(dict(label=spec['label'],guarded_command=spec['guarded_command'],child_command=inv['command'],memory_max_bytes=inv['memoryMax'],swap_max_bytes=inv['swapMax'],wall_deadline_seconds=inv['wallDeadlineSeconds'],inactivity_deadline_seconds=inv['inactivityDeadlineSeconds'],effective_memory_max=limits['memory.max'],effective_swap_max=limits['memory.swap.max'],exit_code=out['exitCode'],literal_stdout=(folder/'stdout').read_text(),literal_stderr=(folder/'stderr').read_text(),result=result))
    m1=runs[0]['result']['rows'];m2=runs[1]['result']['rows'];summary={}
    for rim in (0.,.5):
        for mismatch in (1.,1.1):
            rr=[r for r in m2 if r['test']=='circular_pair_radiation' and r['rim_ratio']==rim and r['mismatch']==mismatch and r['omega_d_over_cs']<=.003]
            slope=float(np.polyfit(np.log([r['omega'] for r in rr]),np.log([r['total_power'] for r in rr]),1)[0]);summary[f'circular_power_exponent_rim_{rim}_mismatch_{mismatch}']=slope
    boxes=[r for r in m2 if r['test']=='box_reactive_control' and r['dx']==.25]
    fit=np.polyfit([1/r['L'] for r in boxes],[r['M_flow'] for r in boxes],1)
    summary['box_1_over_L_extrapolated_M_flow']=float(fit[-1]);summary['box_extrapolation_relative_error']=float(fit[-1]/boxes[0]['M_infinite']-1)
    summary['stop']='Stop before M3: live relaxed fixed-drop pair with nonzero linear rim has a nonvanishing radial monopole radiation resistance as omega tends to zero at fixed separation. Translation and constant-intake circular tests do not exhibit that obstruction.'
    summary['not_done']=['M3 reserved evaluations/predictions','Live collective-coordinate trajectories','Direct 3D wave-PDE trajectories','Formal two-leg review']
    print(json.dumps(summary),flush=True)
    fig,ax=plt.subplots(2,2,figsize=(10,7.2),constrained_layout=True)
    for rim,marker in ((0.,'o'),(.5,'s')):
        rr=sorted([r for r in m1 if r['test']=='rest_closure' and r['order']==6 and r['sigma']==rim],key=lambda r:r['c_s'])
        ax[0,0].plot([r['c_s']/r['c_gamma'] for r in rr],[r['M_canonical']/r['E_over_c2'] for r in rr],marker+'-',label=f'S/a={rim:g}')
    ax[0,0].axhline(1,color='gray',lw=.8);ax[0,0].set(xlabel=r'$c_s/c_\gamma$',ylabel=r'$M/(E_0/c^2)$',title='Conditional virial mass closure');ax[0,0].legend()
    rr=[r for r in m2 if r['test']=='single_impedance' and r['rim_ratio']==.5]
    ax[0,1].loglog([r['omega_R_over_cs'] for r in rr],[r['gamma_over_Momega'] for r in rr]);ax[0,1].set(xlabel=r'$\omega R/c_s$',ylabel=r'$\gamma_{\rm translation}/(M\omega)$',title='Single-mouth translation')
    for mismatch in (1.,1.1):
        rr=[r for r in m2 if r['test']=='circular_pair_radiation' and r['rim_ratio']==.5 and r['mismatch']==mismatch]
        ax[1,0].loglog([r['omega_d_over_cs'] for r in rr],[r['total_power'] for r in rr],'o-',label='common D/M' if mismatch==1 else '10% D/M mismatch')
    ax[1,0].set(xlabel=r'$\Omega d/c_s$',ylabel='Acoustic power',title='Prescribed circular sources');ax[1,0].legend()
    for d in (40.,80.,160.):
        rr=[r for r in m2 if r['test']=='radial_drag_limit' and r['rim_ratio']==.5 and r['d']==d]
        ax[1,1].loglog([r['omega'] for r in rr],[r['gamma_over_reduced_mass_omega'] for r in rr],'o-',label=f'd={d:g}')
    ax[1,1].set(xlabel=r'$\Omega$ (substrate time)',ylabel=r'$\gamma_{\rm radial}/(\mu\Omega)$',title='Live relaxed radii: monopole channel');ax[1,1].legend()
    for axis in ax.flat:axis.grid(alpha=.2)
    a.figure_output.parent.mkdir(parents=True,exist_ok=True);fig.savefig(a.figure_output,dpi=180);plt.close(fig)
    hashes={str(path):hashlib.sha256(Path(path).read_bytes()).hexdigest() for path in cfg['source_files']}
    hashes[str(a.input)]=hashlib.sha256(a.input.read_bytes()).hexdigest()
    manifest=dict(base_commit=cfg['base_commit'],review_status='unreviewed working results; stopped before milestone 3',production_states_loaded=False,radius_3_sampled=False,reserved_radii_evaluated=False,source_sha256=hashes,versions=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,sympy=sympy.__version__,matplotlib=matplotlib.__version__),runs=runs,summary=summary,figure=dict(path=str(a.figure_output),sha256=hashlib.sha256(a.figure_output.read_bytes()).hexdigest()),packaging_guarded_command=cfg['packaging_guarded_command'])
    a.output.parent.mkdir(parents=True,exist_ok=True);a.output.write_text(json.dumps(manifest,indent=2)+'\n')
if __name__=='__main__':main()
