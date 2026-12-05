"""Layout-only correction using preserved plotted arrays; no physics replay."""
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
D=Path('research/pde_ledger_v3/_measurements/path_a_stage1_a1_data');F=Path('software/stage1_solver/reports/figures')
rows=json.loads((D/'progress_figure_1715_labels_data.json').read_text())
poles=rows['physical_R1_points'];statics=rows['smooth_scalar_static'];spectra=rows['saved_KK_positive_eigenvalues'];bands=rows['portal_PV_boundary_ranges'];epses=['0p1','0p01','0p001']
def emit(k,v):rows[k]=v;print(json.dumps({'key':k,'value':v}),flush=True)
emit('layout_source',{'source':'progress_figure_1715_labels_data.json','numerical_data_recomputed':False,'changes':'Move annotations into titles or legends to remove overlap with data.'})
plt.rcParams.update({'font.size':11,'axes.spines.top':False,'axes.spines.right':False,'axes.titlesize':13,'figure.facecolor':'white'})
fig,axes=plt.subplots(2,2,figsize=(13.5,9.5));colors=['#176B9B','#C75C31','#4B885A']
ax=axes[0,0]
for ch,label,color in [('FW','spin 2',colors[0]),('FR','spin 0',colors[1])]:
    pts=np.array(poles[ch]);ax.scatter(pts[:,0],pts[:,1],s=8,alpha=.75,label=label,color=color,rasterized=True)
ax.set_yscale('log');ax.set_xlabel(r'$\mathrm{Re}\,z/\Lambda^2$');ax.set_ylabel(r'$\mathrm{Im}\,z/\Lambda^2$');ax.set_title('A  Sharp R1: physical-sheet poles\nPop-S0, m/Λ=0.01; upper half-plane',loc='left',fontsize=12);ax.legend(frameon=False)
ax=axes[0,1]
for eps,c in zip(epses,colors):
    v=np.array(statics[eps]);label=r'$\epsilon='+eps.replace('p','.')+'$';ax.plot(v[:,0],v[:,1],color=c,label=label);ax.plot(v[:,0],v[:,2],'--',color=c)
ax.set_xscale('log');ax.set_xlabel(r'$r\kappa$');ax.set_ylabel(r'Potential / $(-GM/r)$');ax.set_title('B  Smooth R3: massless minimal scalar',loc='left');ax.legend(frameon=False,loc='upper right',title=r'Solid: $\Phi$   dashed: $\Psi$',title_fontsize=10);ax.axhline(1,color='#888',lw=.7,zorder=0)
ax=axes[1,0]
for eps,c in zip(epses,colors):ax.plot(range(1,13),spectra[eps],'-o',ms=3.5,color=c,label=r'$\epsilon='+eps.replace('p','.')+'$')
ax.set_xlabel('Positive KK mode index n');ax.set_ylabel(r'$\lambda_n/\kappa^2$');ax.set_title('C  Bilayer spectrum: saved refined estimates',loc='left');ax.legend(frameon=False,title='Exact zero mode omitted',title_fontsize=9)
ax=axes[1,1]
for p,c in [('P1',colors[0]),('P2',colors[1])]:
    lo=np.array([r['minimum'] for r in bands[p]]);hi=np.array([r['maximum'] for r in bands[p]]);ax.fill_between(range(4),lo,hi,color=c,alpha=.16);ax.plot(range(4),lo,'o-',color=c,label=p+' PV scan range');ax.plot(range(4),hi,':',color=c)
ax.set_xticks(range(4),['0','0.1','1','10']);ax.set_yscale('log');ax.set_xlabel(r'$M_{\rm bulk}/\Lambda$');ax.set_ylabel(r'One-loop boundary on $|g_{\rm bulk}|$');ax.set_title('D  Portal Lorentz-decoupling boundaries',loc='left');ax.legend(frameon=False,loc='upper left',title=r'$|\Delta c/c|<10^{-15}$; four PV pairs',title_fontsize=10)
for ax in axes.flat:ax.grid(alpha=.18)
fig.suptitle('Path A — Stage A1: completed measured subsets',fontsize=18,y=.98)
fig.text(.5,.935,'INCOMPLETE STAGE · baseline 73289231e · no global bilayer pole census or gate verdict',ha='center',fontsize=11,color='#8A4733')
fig.text(.06,.025,'Pole centers have separate certified enclosures. Static order and mesh differences are separate controls, not total error bounds.\nKK values are refined estimates. Portal boundaries are one-loop, regulator-dependent results; proper-time results are in the tables.',fontsize=9,color='#444')
fig.subplots_adjust(left=.085,right=.97,bottom=.115,top=.87,hspace=.34,wspace=.29)
F.mkdir(parents=True,exist_ok=True);path=F/'path_a_stage1_a1_progress_1715_layout.png';fig.savefig(path,dpi=180);plt.close(fig)
emit('artifact',{'path':str(path),'complete_stage_figure':False,'panels':4});(D/'progress_figure_1715_layout_record.json').write_text(json.dumps(rows,indent=2)+'\n')
