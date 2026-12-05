"""Round 2 labels only; render the previously saved figure arrays, no physics replay."""
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
D=Path('research/pde_ledger_v3/_measurements/path_a_stage1_a1_data')
F=Path('software/stage1_solver/reports/figures/path_a_stage1_a1.png')
data=json.loads((D/'final_figure_data.json').read_text())
saved=data['saved_figure_arrays']
assessment={'scalar_time':data['scalar_time']}
cut=data['cut_comparisons']
complexrows=data['capped_complex_comparison_roots']
print(json.dumps({'key':'saved_plot_operands','value':data}),flush=True)
print(json.dumps({'key':'label_revision','value':{'Panel_B':'Coexist with spin-0 growing modes (certified ε=0.1; counted ε=0.01)','Panel_E':'30 unresolved reference roots (+inf continuum bound)','Panel_F':'P1 converges; P2 grows with M_PV (no regulator-independent bound)','scientific_recomputation':False,'saved_data_modified':False}}),flush=True)
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.titlesize':12,'figure.facecolor':'white'})
fig,axes=plt.subplots(3,2,figsize=(14,14));colors=['#176B9B','#C75C31','#4B885A','#8653A1','#AB8321','#444444']
ax=axes[0,0]
for ch,label,col in [('FW','spin 2',colors[0]),('FR','spin 0',colors[1])]:
    points=np.array(saved['physical_R1_points'][ch]);ax.scatter(points[:,0],points[:,1],s=7,alpha=.65,label=label,color=col,rasterized=True)
ax.set_yscale('log');ax.set_xlabel(r'$\mathrm{Re}\,z/\Lambda^2$');ax.set_ylabel(r'$\mathrm{Im}\,z/\Lambda^2$');ax.set_title('A  Sharp R1: physical-sheet poles\nMinimal scalar, m/Λ=0.01; infinite families proved',loc='left');ax.legend(frameon=False)
ax=axes[0,1]
for eps,col in zip(['0p1','0p01','0p001'],colors):
    v=np.array(saved['smooth_scalar_static'][eps]);ax.plot(v[:,0],v[:,1],color=col,label=r'$\epsilon='+eps.replace('p','.')+'$');ax.plot(v[:,0],v[:,2],'--',color=col)
ax.set_xscale('log');ax.set_xlabel(r'$r\kappa$');ax.set_ylabel(r'Potential / $(-GM/r)$');ax.set_title('B  Smooth R3: minimal-scalar static potentials\nCoexist with spin-0 growing modes\n(certified ε=0.1; counted ε=0.01)',loc='left');ax.legend(frameon=False,title=r'Solid: $\Phi$   dashed: $\Psi$',title_fontsize=9);ax.axhline(1,color='#888',lw=.7,zorder=0)
ax=axes[1,0]
for k,col in zip(['.01','.1','.5','1','2','5'],colors):
    rows=[r for r in assessment['scalar_time'] if r['k']==k];ax.plot([float(r['t']) for r in rows],[float(r['regular_continuum_refined']) for r in rows],'o-',color=col,label='k/κ='+k)
ax.set_xlabel(r'$tc\kappa$');ax.set_ylabel(r'$G_{\rm ret}-G_{\rm origin}$ in $c/(h\kappa^3)$');ax.set_title('C  Smooth R3: scalar spin-2 causal response\nε=0.1; three time samples per momentum',loc='left');ax.legend(frameon=False,ncol=2,fontsize=9)
ax=axes[1,1]
values=cut['available_comparisons'];labels=[r['k']+' / '+r['t'] for r in values];diff=np.array([abs(float(r['five_eta_difference'])) for r in values]);mesh=np.array([float(r['mesh_difference']) for r in assessment['scalar_time']]);ax.semilogy(range(len(diff)),np.maximum(diff,1e-99),'o',color=colors[0],label='Cut Abel extrapolation vs Bromwich');ax.semilogy(range(len(mesh)),np.maximum(mesh,1e-99),'x',color=colors[1],label='Bromwich spectral-mesh difference');ax.set_xticks(range(len(labels)),labels,rotation=70,fontsize=7);ax.set_xlabel('k/κ / tcκ');ax.set_ylabel('Absolute response difference');ax.set_title('D  Independent response controls\nObserved differences; no total error theorem',loc='left');ax.legend(frameon=False,fontsize=9)
ax=axes[2,0]
for pop,col in zip(['Pop-D_m0','Pop-D_m0.1','Pop-PathB','Pop-Mix1','Pop-Mix2'],colors):
    rows=[r for r in complexrows if r['population']==pop]
    if rows:ax.scatter([float(r['Re']) for r in rows],[float(r['Im']) for r in rows],facecolors='none',edgecolors=col,s=55,label=pop.replace('Pop-',''))
ax.set_xlim(-80,200);ax.set_ylim(0,64);ax.set_xlabel(r'$\mathrm{Re}\,z/\kappa^2$');ax.set_ylabel(r'$\mathrm{Im}\,z/\kappa^2$');ax.set_title('E  Smooth R3: capped complex search, ε=0.1\n30 unresolved reference roots (+inf continuum bound)',loc='left');ax.legend(frameon=False,fontsize=9,ncol=2)
ax=axes[2,1]
for portal,col in [('P1',colors[0]),('P2',colors[1])]:
    rows=saved['portal_PV_boundary_ranges'][portal];low=np.array([r['minimum'] for r in rows]);high=np.array([r['maximum'] for r in rows]);ax.fill_between(range(4),low,high,color=col,alpha=.16);ax.plot(range(4),low,'o-',color=col,label={'P1':'P1 PV scan range (convergent)','P2':'P2 PV scan range (UV-divergent, scan-specific)'}[portal]);ax.plot(range(4),high,':',color=col)
ax.set_xticks(range(4),['0','0.1','1','10']);ax.set_yscale('log');ax.set_xlabel(r'$M_{\rm bulk}/\Lambda$');ax.set_ylabel(r'One-loop boundary on $|g_{\rm bulk}|$');ax.set_title('F  Lorentz-decoupling boundaries\nP1 converges; P2 grows with M_PV\n(no regulator-independent bound)',loc='left');ax.legend(frameon=False,title=r'$|\Delta c/c|<10^{-15}$',title_fontsize=10,fontsize=9)
for ax in axes.flat:ax.grid(alpha=.18)
fig.suptitle('Path A — Stage A1: final capped coverage',fontsize=20,y=.982)
fig.text(.5,.953,'Baseline 73289231e · numerical estimates and certified domains distinguished · no gate verdict',ha='center',fontsize=11)
fig.text(.075,.022,'h = ħc/(32π²). Negative-time scalar response is zero by its retarded spectral construction.\nThe capped R3 search excludes the real-axis strip, unbounded exterior and adjacent sheets. See methods for exact coverage and uncertainty.',fontsize=9,color='#444')
fig.subplots_adjust(left=.085,right=.97,bottom=.09,top=.91,hspace=.52,wspace=.28)
fig.savefig(F,dpi=180);plt.close(fig)
print(json.dumps({'key':'artifact','value':{'path':str(F),'panels':6,'scope_capped':True,'visual_inspection_pending':True}}),flush=True)
