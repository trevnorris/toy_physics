#!/usr/bin/env python3
"""Plot saved partial A1 results only; no new physics calculations."""
import argparse
import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--data',type=Path,required=True)
    p.add_argument('--figure',type=Path,required=True);a=p.parse_args()
    def read(name):return json.loads((a.data/name).read_text())
    spectrum=read('r3_spectrum.json')
    epses=['0.1','0.01','0.001'];colors=['#286b8c','#c16b36','#4e8b63']
    portals={(portal,m):read('portal_'+portal.lower()+'_m'+m.replace('.','p')+'.json')
             for portal in ['P1','P2'] for m in ['0','0.1','1','10']}
    plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,
                         'axes.titleweight':'bold','font.family':'DejaVu Sans'})
    fig,axes=plt.subplots(2,2,figsize=(13,9))
    for eps,color in zip(epses,colors):
        rows=spectrum['eps_'+eps+'_KK_truncation']['massless_scalar_EH_moment_sums']
        resolved=read('r3_resolvent_eps'+eps.replace('.','p')+'.json')['moment_N8192_q64']
        vals=[float(row['smooth_n2_I1_sum_over_kappa2']) for row in rows]+[float(resolved['smooth_I1_sum_over_kappa2'])]
        axes[0,0].plot(range(4),vals,'o-',color=color,label=r'$\epsilon=$'+eps)
    axes[0,0].set_xticks(range(4),['N criterion','2N','4N','Resolvent\n8192 intervals'])
    axes[0,0].set_ylabel(r'Massless scalar $I_1/\kappa^2$')
    axes[0,0].set_title('Smooth KK window: cutoff dependence')
    axes[0,0].legend(loc='center left',bbox_to_anchor=(.02,.58))
    for eps,color in zip(epses,colors):
        fem=spectrum['eps_'+eps+'_FEM_1024']['lambda_over_kappa2'][1:7]
        fd=spectrum['eps_'+eps+'_FD_1024']['lambda_over_kappa2'][1:7]
        axes[0,1].plot(range(1,7),fem,'o-',color=color,label=r'$\epsilon=$'+eps+' FEM')
        axes[0,1].plot(range(1,7),fd,'x',color=color,markersize=7)
    axes[0,1].set_xlabel('Positive mode index n')
    axes[0,1].set_ylabel(r'$\lambda_n/\kappa^2$')
    axes[0,1].set_title('KK spectrum: two discretizations')
    axes[0,1].legend(fontsize=9)
    axes[0,1].text(.02,.72,'Crosses: independent Dirichlet FD',transform=axes[0,1].transAxes,va='top',fontsize=9)
    for portal,color in [('P1','#286b8c'),('P2','#c16b36')]:
        for key,style,label in [('PV_20_40_dps60','o-','PV (20, 40)'),('PV_160_320_dps60','s--','PV (160, 320)')]:
            bounds=[float(portals[portal,m][key]['g_bound_one_loop']) for m in ['0','0.1','1','10']]
            axes[1,0].plot(range(4),bounds,style,color=color,label=portal+' '+label)
    axes[1,0].set_xticks(range(4),['0','0.1','1','10'])
    axes[1,0].set_yscale('log');axes[1,0].set_xlabel(r'$M_{\rm bulk}/\Lambda$')
    axes[1,0].set_ylabel(r'Provisional one-loop $|g_{\rm bulk}|$ boundary')
    axes[1,0].set_title(r'PV scans: $|\Delta c/c|<10^{-15}$')
    axes[1,0].legend(fontsize=8)
    for portal,color in [('P1','#286b8c'),('P2','#c16b36')]:
        vals=[float(portals[portal,'0']['PT_'+str(c)+'_dps60']['speed_coefficient']) for c in [1,2,4,8]]
        axes[1,1].plot([1,2,4,8],vals,'o-',color=color,label=portal)
    axes[1,1].axhline(0,color='#777777',linewidth=.8)
    axes[1,1].set_xlabel(r'$\Lambda_{\rm pt}/\Lambda$')
    axes[1,1].set_ylabel(r'Coefficient of $g_{\rm bulk}^2$ in $\Delta c/c$')
    axes[1,1].set_title('Proper-time scans, massless bulk field')
    axes[1,1].legend()
    axes[1,1].text(.02,.03,'P2 uses the literal supplied determinant sign',transform=axes[1,1].transAxes,va='top',fontsize=8)
    fig.suptitle('Path A — Stage A1 partial measurements',fontsize=17,fontweight='bold')
    fig.text(.5,.025,'Two Wolfram verifications emitted kernel messages. Independent verification and the pole / spectral / real-time census remain incomplete.',ha='center',fontsize=9,color='#555555')
    fig.tight_layout(rect=(0,.055,1,.95));a.figure.parent.mkdir(parents=True,exist_ok=True)
    fig.savefig(a.figure,dpi=160);plt.close(fig)
    observation={'figure':str(a.figure),'source_data':'saved KK and portal outputs only','stage_complete':False,
                 'no_new_physics_calculation':True,'visual_inspection':'required after rendering'}
    (a.data/'package_plot.json').write_text(json.dumps(observation,indent=2)+'\n')
    print(json.dumps(observation),flush=True)


if __name__=='__main__':main()
