"""Package the Kepler/predeclaration/reserved/initial-force results, without new physics runs."""
import argparse,hashlib,json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def main():
    p=argparse.ArgumentParser();p.add_argument('--input',type=Path,required=True);p.add_argument('--output',type=Path,required=True);p.add_argument('--figure-output',type=Path,required=True);a=p.parse_args();cfg=json.loads(a.input.read_text());runs=[]
    for spec in cfg['runs']:
        folder=Path(spec['log_directory']);inv=json.loads((folder/'invocation.json').read_text());out=json.loads((folder/'outcome.json').read_text());limits=json.loads((folder/'effective-limits.json').read_text());res=json.loads(Path(spec['result']).read_text())
        runs.append(dict(label=spec['label'],command=spec['command'],result_path=spec['result'],result_sha256=sha(spec['result']),result=res,literal_stdout=(folder/'stdout').read_text(),literal_stderr=(folder/'stderr').read_text(),exit_code=out['exitCode'],memory_max_bytes=inv['memoryMax'],swap_max_bytes=inv['swapMax'],wall_deadline_seconds=inv['wallDeadlineSeconds'],inactivity_deadline_seconds=inv['inactivityDeadlineSeconds'],effective_memory_max=limits['memory.max'],effective_swap_max=limits['memory.swap.max']))
    dec=runs[0]['result'];reserved=runs[1]['result'];initial=runs[2]['result'];summary={}
    summary['reserved_max_abs_fractional_residual']=max(abs(v) for r in reserved['rows'] if r['test']=='reserved_evaluation' for v in r['fractional_residuals'].values())
    summary['predeclaration_hash_matches_evaluation_pin']=sha(runs[0]['result_path'])==reserved['predeclaration_sha256']
    for z in (0.,.5):
        rows=[r for r in initial['rows'] if r['rim_ratio']==z and r['radii_mode']=='relaxed'];rows.sort(key=lambda r:r['d']);summary[f'initial_a40_over_a80_rim_{z}']=rows[0]['accelerations'][0]/rows[1]['accelerations'][0]
    summary['status']='Kepler criterion updated; M3.1 and declarations complete. Initial unexpanded static force has physical finite-separation corrections. Trajectory execution pending clarification of the original strict M3 stop rule.'
    print(json.dumps(summary),flush=True)
    fig,ax=plt.subplots(1,2,figsize=(10,4.2),constrained_layout=True)
    kr=[r for r in dec['rows'] if r['test']=='kepler_drag' and r['rim_ratio']==.5]
    ax[0].loglog([r['d'] for r in kr],[r['raw_gamma_over_mu_omega'] for r in kr],'o-',label='Relaxed fixed-drop pair')
    ax[0].loglog([r['d'] for r in kr],[r['leading_ratio'] for r in kr],'--',label=r'Leading $0.16(v/c)^5$')
    ax[0].set(xlabel='Separation d',ylabel=r'$\gamma_d/(\mu\Omega_K)$',title='Kepler-limit monopole loss');ax[0].legend()
    for z in (0.,.5):
        for kind in ('relaxed','held'):
            if z==.5 and kind=='held':continue
            rr=[r for r in initial['rows'] if r['rim_ratio']==z and r['radii_mode']==kind]
            ax[1].plot([1/r['d'] for r in rr],[r['force_over_predeclared_newtonian'] for r in rr],'o-',label=f'S/a={z:g}, {kind}')
    ax[1].axhline(1,color='gray',lw=.8);ax[1].set(xlabel='Inverse separation 1/d',ylabel=r'$F/F_{\rm isolated\ Newtonian}$',title='Initial force: physical shielding');ax[1].legend()
    for axis in ax:axis.grid(alpha=.2)
    a.figure_output.parent.mkdir(parents=True,exist_ok=True);fig.savefig(a.figure_output,dpi=180);plt.close(fig)
    result=dict(base_commit=cfg['base_commit'],predecessor=dict(path=cfg['predecessor'],sha256=sha(cfg['predecessor'])),source_sha256={path:sha(path) for path in cfg['source_files']+[str(a.input)]},runs=runs,summary=summary,figure=dict(path=str(a.figure_output),sha256=sha(a.figure_output)),packaging_command=cfg['packaging_command'],review_status='Uncommitted; formal two-leg review pending',production_states_loaded=False,radius_3_sampled=False)
    a.output.parent.mkdir(parents=True,exist_ok=True);a.output.write_text(json.dumps(result,indent=2)+'\n')
if __name__=='__main__':main()
