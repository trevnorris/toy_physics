"""Plot completed measured subsets; explicitly not a complete-stage figure."""
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
D=Path('research/pde_ledger_v3/_measurements/path_a_stage1_a1_data');F=Path('software/stage1_solver/reports/figures');rows={}
def load(n):return json.loads((D/(n+'.json')).read_text())
def emit(k,v):rows[k]=v;print(json.dumps({'key':k,'value':v}),flush=True)
catalog=load('sharp_annular_catalog_pop01');inner=load('sharp_circle_strip_origin_pop01');poles={}
for ch in ['FW','FR']:
    points=[]
    for row in inner['catalog']:
        if row['channel']!=ch or row['sheet']!='physical' or 'z' not in row:continue
        z=row['z'];x,y=float(z['real']),float(z['imag'])
        if y>0:points.append([x,y])
    for row in catalog['catalog']:
        if row['channel']==ch and row['signed_sheet']==0:
            z=row['comparison_center'];points.append([float(z['real']),float(z['imag'])])
    poles[ch]=points
emit('physical_R1_points',poles)
epses=['0p1','0p01','0p001'];statics={};spectra={}
for eps in epses:
    data=load('static_stable_assessment' if eps=='0p1' else 'static_stable_assessment_eps'+eps+'_m0');statics[eps]=[]
    for i in range(17):
        row=data[f'mesh65536_Pop-S0_m0_r{i}'];statics[eps].append([float(row['r_kappa']),*map(float,row['Phi_Psi_over_minus_GM_by_r'])])
    grid=load('r3_smooth_grid_eps'+eps);spectra[eps]=[float(v) for v in grid['Richardson_N65536']['positive_lambda_over_kappa2'][:12]]
emit('smooth_scalar_static',statics);emit('saved_KK_positive_eigenvalues',spectra)
portal=load('response_reconciliation')['portal_table_operands'];bands={}
for p in ['P1','P2']:
    bands[p]=[]
    for m in ['0','0.1','1','10']:
        subset=[r for r in portal if r['case'].startswith(p+('_m' if p=='P1' else '_')+m.replace('.','p')+'_PV_')];values=[float(r['g_strict_upper_boundary']) for r in subset]
        bands[p].append({'mass':m,'minimum':min(values),'maximum':max(values),'cases':[r['case'] for r in subset]})
emit('portal_PV_boundary_ranges',bands)
(D/'progress_figure_1715_labels_data.json').write_text(json.dumps(rows,indent=2)+'\n')
plt.rcParams.update({'font.size':11,'axes.spines.top':False,'axes.spines.right':False,'axes.titlesize':13,'figure.facecolor':'white'})
fig,axes=plt.subplots(2,2,figsize=(13.5,9.5));colors=['#176B9B','#C75C31','#4B885A']
ax=axes[0,0]
for ch,label,color in [('FW','spin 2',colors[0]),('FR','spin 0',colors[1])]:
    pts=np.array(poles[ch]);ax.scatter(pts[:,0],pts[:,1],s=8,alpha=.75,label=label,color=color,rasterized=True)
ax.set_yscale('log');ax.set_xlabel(r'$\mathrm{Re}\,z/\Lambda^2$');ax.set_ylabel(r'$\mathrm{Im}\,z/\Lambda^2$');ax.set_title('A  Sharp R1: saved physical-sheet poles',loc='left');ax.legend(frameon=False);ax.text(.02,.03,r'Pop-S0, $m/\Lambda=0.01$; upper half-plane',transform=ax.transAxes,fontsize=9)
ax=axes[0,1]
for eps,c in zip(epses,colors):
    v=np.array(statics[eps]);label=r'$\epsilon='+eps.replace('p','.')+'$';ax.plot(v[:,0],v[:,1],color=c,label=label);ax.plot(v[:,0],v[:,2],'--',color=c)
ax.set_xscale('log');ax.set_xlabel(r'$r\kappa$');ax.set_ylabel(r'Potential / $(-GM/r)$');ax.set_title('B  Smooth R3: massless minimal scalar',loc='left');ax.legend(frameon=False,loc='upper right');ax.text(.04,.93,r'Solid: $\Phi$     dashed: $\Psi$',transform=ax.transAxes,va='top',fontsize=10);ax.axhline(1,color='#888',lw=.7,zorder=0)
ax=axes[1,0]
for eps,c in zip(epses,colors):ax.plot(range(1,13),spectra[eps],'-o',ms=3.5,color=c,label=r'$\epsilon='+eps.replace('p','.')+'$')
ax.set_xlabel('Positive KK mode index n');ax.set_ylabel(r'$\lambda_n/\kappa^2$');ax.set_title('C  Bilayer spectrum: saved refined estimates',loc='left');ax.legend(frameon=False);ax.text(.03,.95,'Exact zero mode omitted from this panel',transform=ax.transAxes,va='top',fontsize=9)
ax=axes[1,1]
for p,c in [('P1',colors[0]),('P2',colors[1])]:
    lo=np.array([r['minimum'] for r in bands[p]]);hi=np.array([r['maximum'] for r in bands[p]]);ax.fill_between(range(4),lo,hi,color=c,alpha=.16);ax.plot(range(4),lo,'o-',color=c,label=p+' PV scan range');ax.plot(range(4),hi,':',color=c)
ax.set_xticks(range(4),['0','0.1','1','10']);ax.set_yscale('log');ax.set_xlabel(r'$M_{\rm bulk}/\Lambda$');ax.set_ylabel(r'One-loop boundary on $|g_{\rm bulk}|$');ax.set_title('D  Portal Lorentz-decoupling boundaries',loc='left');ax.legend(frameon=False,loc='best');ax.text(.03,.03,r'$|\Delta c/c|<10^{-15}$; four prescribed PV pairs',transform=ax.transAxes,fontsize=9)
for ax in axes.flat:ax.grid(alpha=.18)
fig.suptitle('Path A — Stage A1: completed measured subsets',fontsize=18,y=.98)
fig.text(.5,.935,'INCOMPLETE STAGE · baseline 73289231e · no global bilayer pole census or gate verdict',ha='center',fontsize=11,color='#8A4733')
fig.text(.06,.025,'Pole centers have separate certified enclosures. Static order and mesh differences are separate controls, not total error bounds.\nKK values are refined estimates. Portal boundaries are one-loop, regulator-dependent results; proper-time results are in the tables.',fontsize=9,color='#444')
fig.subplots_adjust(left=.085,right=.97,bottom=.115,top=.87,hspace=.34,wspace=.29)
F.mkdir(parents=True,exist_ok=True);path=F/'path_a_stage1_a1_progress_1715_labels.png';fig.savefig(path,dpi=180);plt.close(fig)
emit('artifact',{'path':str(path),'complete_stage_figure':False,'panels':4});(D/'progress_figure_1715_labels_data.json').write_text(json.dumps(rows,indent=2)+'\n')
