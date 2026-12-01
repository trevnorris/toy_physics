#!/usr/bin/env python3
"""Render frozen evidence and completed post-baseline outputs, never physics.

No evolution, root solve, interpolation, fit, or solver import occurs here.
All selected scalar tokens (including nulls) are printed before finite guards.
The inverse-volume reference is a labeled analytic curve, not a fit to data.
Run through the supplied shared memory/zero-swap guard.
"""
import argparse,hashlib,json,os
from pathlib import Path


def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    p=argparse.ArgumentParser();p.add_argument('--input',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args()
    root=a.input.resolve();out=a.output.resolve();out.mkdir(parents=True,exist_ok=True)
    os.environ['MPLCONFIGDIR']=str(root/'_scratch/mpl-cache')
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import numpy as np
    from render_schematics import render_schematics
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.labelsize':10,'axes.titlesize':10,'legend.fontsize':8,'pdf.fonttype':42,'ps.fonttype':42,'savefig.bbox':'tight'})
    colors=['#126782','#c05d20','#6b4897','#287c56'];records=[];inputs={};outputs=[];cache={};reference_curves=[]
    base='evidence/research/pde_ledger_v3/_measurements/'
    special={'optics':'calculations/option_b/optics/summary_results.json','em':'calculations/option_b/em/summary_results.json','b1':'calculations/b1_results.json'}
    def source(name):return special.get(name,base+name+'.json')
    def load(name):
        if name not in cache:
            rel=source(name);path=root/rel;inputs[rel]=sha(path);cache[name]=json.loads(path.read_text(),parse_float=str,parse_int=str)
        return cache[name]
    def pick(name,pointer,units='box units',preparation=None,stat='recorded sample',transform=None):
        v=load(name)
        for part in pointer.strip('/').split('/'):v=v[int(part)] if isinstance(v,list) else v[part]
        rec={'source':source(name),'selector':pointer,'original_literal':v,'units':units,'preparation':preparation or {},'statistic_window':stat}
        if transform:rec['display_transform']=transform
        records.append(rec);print(json.dumps(rec),flush=True)
        if v is None:return None
        f=float(v)
        if not np.isfinite(f):raise ValueError('Nonfinite selected value; raw token already emitted')
        return abs(f) if transform=='absolute_value' else f
    def get(name,array,match,field,units='box units',stat='recorded sample',transform=None):
        rows=load(name)[array];hits=[i for i,r in enumerate(rows) if all(str(r.get(k))==str(v) for k,v in match.items())]
        if len(hits)!=1:raise ValueError((name,match,hits))
        return pick(name,'/'+array+'/'+str(hits[0])+'/'+field,units,match,stat,transform)
    def three_panels():
        fig=plt.figure(figsize=(8.2,5.2),constrained_layout=True)
        grid=fig.add_gridspec(2,2,height_ratios=[1,0.85])
        return fig,[fig.add_subplot(grid[0,0]),fig.add_subplot(grid[0,1]),fig.add_subplot(grid[1,:])]
    def save(fig,name,rule):
        if name in ['retardation','guided_interface','width_sweep']:
            for axis in fig.axes:
                axis.title.set_fontsize(11);axis.xaxis.label.set_fontsize(11);axis.yaxis.label.set_fontsize(11);axis.tick_params(labelsize=10)
                if axis.get_legend():
                    for item in axis.get_legend().get_texts():item.set_fontsize(9)
                for item in axis.texts:item.set_fontsize(9)
        path=out/(name+'.pdf');fig.savefig(path,metadata={'Creator':'Paper 2 stored-data vector renderer','CreationDate':None,'ModDate':None});plt.close(fig)
        outputs.append({'path':path.name,'sha256':sha(path),'selection_rule':rule})
    # Refuse partial supplements; no unavailable result is replaced with a target.
    optical=load('optics');electromagnetic=load('em')
    print(json.dumps({'source':source('optics'),'incomplete_runs':optical.get('incomplete_runs'),'run_inventory':optical.get('run_inventory')}),flush=True)
    if optical.get('incomplete_runs') or any(r.get('status')!='completed' for r in optical['runs'].values()):raise ValueError('Optical supplement is incomplete')
    expected_em=set(electromagnetic['config']['runs']);actual_em={r['name'] for r in electromagnetic['rows'] if r['test']=='inventory'}
    print(json.dumps({'source':source('em'),'expected_runs':sorted(expected_em),'inventory_runs':sorted(actual_em)}),flush=True)
    if expected_em!=actual_em:raise ValueError('Electromagnetic supplement inventory is incomplete')
    # The reducer requires completed controls; verify its exact input hashes here.
    for rel,h in electromagnetic['input_sha256'].items():
        if sha(root/rel)!=h:raise ValueError('Electromagnetic reducer input changed: '+rel)
    for rec in optical['inputs'].values():
        if sha(root/rec['path'])!=rec['sha256']:raise ValueError('Optical reducer input changed: '+rec['path'])
    for rel in ['render_schematics.py','schematic_layout.json']:inputs[rel]=sha(root/rel)
    schematic=render_schematics(root/'schematic_layout.json',out)
    outputs.extend({**x,'selection_rule':'Conceptual geometry/model-dependency schematics; labels and coordinates come from schematic_layout.json, not numerical measurements.'} for x in schematic['outputs'])
    S1='charge_light_stage1_discriminators';S2='charge_light_stage2_summary_closeout';SH='charge_light_stage2_sharp_summary'

    fig,ax=plt.subplots(1,3,figsize=(10.4,3.1),layout='constrained')
    for i,protocol in enumerate(['A_open_transfer','B_closed_loop_refined','C_mismatch_01_refined']):
        v=get(S1,'lattice_summaries',{'protocol':protocol},'post_E_zero','lattice energy','post-drive time mean');ax[0].scatter(i,v,color=colors[i],s=45,zorder=3)
    ax[0].set(yscale='log',xticks=range(3),xticklabels=['Open\ntransfer','Closed\nloop','1%\nmismatch'],ylabel='Bare-null energy (lattice units)',title='(a) Attachment changes',ylim=(1e-40,1e-8));ax[0].text(1,2e-38,'roundoff',ha='center',va='bottom',fontsize=9)
    eps=[];rat=[]
    for i in range(3):
        eps.append(get(S1,'comparisons',{'test':'mismatch_scaling'},'epsilon/'+str(i),'dimensionless','prescribed mismatch'))
        rat.append(get(S1,'comparisons',{'test':'mismatch_scaling'},'Ezero_over_Etransverse/'+str(i),'dimensionless','post-drive mean energy ratio'))
    ax[1].loglog(eps,rat,'o-',color=colors[1]);ax[1].set(xlabel='Imposed mismatch',ylabel='Null / transverse energy',title='(b) Closure mismatch')
    for i,prot in enumerate(['M1_symmetric','M2_single_spring']):
        for fld,delta,marker,col in [('post_E_zero',-.12,'o',colors[0]),('post_E_gapped',.12,'s',colors[1])]:
            v=get(S2,'rows',{'test':'lattice_summary','name':'monopole','protocol':prot},fld,'lattice energy','post-hop time mean');ax[2].scatter(i+delta,v,marker=marker,color=col,s=40,label=('Bare null' if fld=='post_E_zero' else 'Gapped') if i==0 else None)
    ax[2].set(yscale='log',xticks=[0,1],xticklabels=['Symmetric','Single spring'],ylabel='Modal energy (lattice units)',title='(c) Rest-offset transport',ylim=(1e-38,1e-12));ax[2].legend(loc='center right');ax[2].text(.5,7e-36,'null: roundoff',ha='center',fontsize=9)
    save(fig,'transport','Named post-drive/post-hop summaries. Different preparations have independent energy budgets; panel heights are not efficiency comparisons. No fit is recomputed.')

    fig,ax=three_panels()
    categories=[('X','Position'),('velocity','Velocity'),('acceleration','Acceleration'),('electric_force_by_source','Electric force')]
    magnetic=[]
    for case,label,col,off,marker in [('e1_L64','Attraction',colors[0],-.10,'o'),('e2_L64','Repulsion',colors[1],.10,'s')]:
        values=[get('em','rows',{'test':'frozen_dual_comparison','name':case,'quantity':q},'max_discrepancy_over_reference_peak','dimensionless','maximum at common integer times 0,...,30 divided by reference peak over the same window') for q,unused in categories]
        for j,v in enumerate(values):
            if v is not None and v>0:ax[0].scatter(j+off,v,color=col,marker=marker,s=36,label=label if j==0 else None)
            elif v==0:ax[0].annotate('0',(j+off,.06),xycoords=('data','axes fraction'),ha='center',color=col,fontsize=8)
        magnetic.append(get('em','rows',{'test':'frozen_dual_comparison','name':case,'quantity':'magnetic_force_by_source'},'max_absolute_discrepancy','EM-box force','maximum absolute target/source/component difference at common integer times 0,...,30'))
    ax[0].set(yscale='log',xticks=range(4),xticklabels=[s for q,s in categories],ylabel='Max discrepancy / reference peak',title='(a) Same-torus code comparison');ax[0].tick_params(axis='x',labelrotation=22);ax[0].legend(loc='upper left',fontsize=8)
    ax[0].text(.03,.03,'Absolute magnetic-force differences\nAttraction: '+f'{magnetic[0]:.2e}'+ '; repulsion: '+f'{magnetic[1]:.2e}',transform=ax[0].transAxes,fontsize=7.4,va='bottom',bbox={'facecolor':'white','edgecolor':'0.85','alpha':.93,'pad':2})
    boxes=['e1_L64','e1_L96','e1_L128'];Ls=[];fields=[]
    for name in boxes:
        Ls.append(get('em','rows',{'test':'box_endpoint','name':name},'L','EM-box length','prescribed periodic box size'))
        fields.append(get('em','rows',{'test':'box_endpoint','name':name},'uniform_E/0','EM electric-field units','absolute x component at t=30',transform='absolute_value'))
    ax[1].plot(Ls,fields,'o-',color=colors[0],label='Evolved uniform field')
    lx=np.linspace(Ls[0],Ls[-1],81);reference=fields[0]*(Ls[0]/lx)**3
    ax[1].plot(lx,reference,'--',color='0.35',label=r'$L^{-3}$ reference, anchored at 64')
    reference_curves.append({'figure':'retardation.pdf','panel':'b','kind':'analytic reference, not a fit','formula':'abs(E0_x at L64,t30)*(64/L)^3','anchor_source':source('em'),'anchor_selection':{'test':'box_endpoint','name':'e1_L64','field':'uniform_E/0'},'L_samples':[repr(float(x)) for x in lx],'values':[repr(float(y)) for y in reference]})
    print(json.dumps({'analytic_reference_curve':reference_curves[-1]}),flush=True)
    ax[1].set(xticks=Ls,xlabel='Periodic box size L',ylabel=r'$|E_{0,x}(t=30)|$',title='(b) Harmonic field and box size');ax[1].ticklabel_format(axis='y',style='sci',scilimits=(0,0));ax[1].legend(fontsize=7.5)
    for field,label,col,marker in [('live_over_open_point_LW_minus_one_mean','Open point-charge LW',colors[0],'o'),('live_over_box_rescaled_LW_plus_uniform_minus_one_mean','Box LW + uniform field',colors[2],'^')]:
        ys=[get('em','rows',{'test':'window','name':name,'body':1},field,'dimensionless','arithmetic mean of pointwise ratios minus one, integer t=24,...,30, body 1') for name in boxes];ax[2].plot(Ls,ys,marker=marker,color=col,label=label)
    ax[2].axhline(0,color='0.5',lw=.8);ax[2].set(xticks=Ls,xlabel='Periodic box size L',ylabel='Mean acceleration ratio − 1',title='(c) Approximate point comparisons');ax[2].legend(fontsize=7.5)
    save(fig,'retardation','Completed independent standard-Maxwell versus frozen-dual body/force samples at the same torus discretization. Relative maxima use whole-window reference peaks; symmetry-zero magnetic force is shown absolutely. Harmonic endpoints are measured, with a labeled inverse-volume analytic reference anchored at L64, not a fit. Separate late-window point/Gaussian comparators remain approximate and need not scale as L^-3.')

    fig,ax=plt.subplots(1,2,figsize=(9.5,3.2),layout='constrained')
    name='charge_light_stage1_bulk';ratios=[r['ratio'] for r in load(name)['rows'] if r['test']=='guided']
    frequency_axis=[get(name,'rows',{'test':'guided','ratio':r},'ratio','dimensionless','prescribed angular-frequency ratio') for r in ratios]
    for fld,label,col in [('c_ph','Phase',colors[0]),('c_g','Group',colors[1])]:
        ys=[get(name,'rows',{'test':'guided','ratio':r},fld,'guide speed','continuum guided branch') for r in ratios];ax[0].semilogx(frequency_axis,ys,'o-',color=col,label=label)
    ax[0].set(xlabel=r'$\omega/\omega_0$',ylabel='Speed (guide units)',title='(a) Guided dispersion');ax[0].legend()
    for drag,col in [('1e-08',colors[0]),('1e-06',colors[1]),('0.0001',colors[2])]:
        ys=[get(name,'rows',{'test':'loss_control','ratio':r,'D_over_Iomega0':drag},'power_log_loss_per_wavelength','dimensionless','dissipative branch control') for r in ratios];ax[1].loglog(frequency_axis,ys,'o-',color=col,label=drag)
    ax[1].set(xlabel=r'$\omega/\omega_0$',ylabel='Log power loss per wavelength',title='(b) Local damping at low frequency');ax[1].legend(title=r'$\gamma_b/(I_b\omega_0)$')
    save(fig,'bulk_response','All six guided frequency samples and all eighteen loss controls. No additional root evaluation; lines join existing observations.')

    from render_option_b_figures import render_option_b_figures
    optical_figs=render_option_b_figures(root,out)
    inputs.update(optical_figs['inputs']);outputs.extend(optical_figs['outputs']);records.extend(optical_figs['numbers'])

    fig,ax=plt.subplots(1,2,figsize=(9.5,3.35),layout='constrained')
    for case,body,label,col,style in [('e1',0,'Attraction, body 1',colors[0],'-'),('e1',1,'Attraction, body 2',colors[1],'-'),('e2',0,'Repulsion',colors[2],'--')]:
        name='charge_light_stage2_em_'+case;ts=[r['t'] for r in load(name)['rows'] if r['test']=='sample'];times=[get(name,'rows',{'test':'sample','t':t},'t','substrate time','recorded integer-time sample') for t in ts];ys=[get(name,'rows',{'test':'sample','t':t},'radial_over_frozen/'+str(body),'dimensionless','acceleration / initial-partner dressed comparator') for t in ts];ax[0].plot(times,ys,style,color=col,label=label)
    ax[0].axhline(1,color='0.6',lw=.7);ax[0].axvspan(8,14,color='0.8',alpha=.35);ax[0].axvline(20,color='0.5',ls=':',lw=.8);ax[0].set(xlabel='Substrate time',ylabel='Acceleration / dressed comparator',title='(a) Causal field dressing');ax[0].legend()
    ts=[r['t'] for r in load(S2)['rows'] if r['test']=='magnetic_comparison'];times=[get(S2,'rows',{'test':'magnetic_comparison','t':t},'t','substrate time','recorded startup comparison time') for t in ts];ys=[get(S2,'rows',{'test':'magnetic_comparison','t':t},'turnon_over_instantaneous_Darwin/0','dimensionless','causal B(0)=0 startup sample') for t in ts]
    ax[1].plot(times,ys,'o-',color=colors[1]);ax[1].axhline(1,color='0.6',lw=.7);ax[1].axvline(20,color='0.5',ls=':',lw=.8);ax[1].set(xlabel='Substrate time',ylabel='Magnetic force / Darwin comparator',title='(b) Causal startup pulse')
    save(fig,'causal_em','All integer-time acceleration samples and all magnetic-comparison startup rows. Shading marks the declared 8–14 window; vertical lines mark the initial separation/c_gamma crossing time. No smoothing or new evolution.')
    data={'source_root':'..','numbers':records,'reference_curves':reference_curves,'derived_display_values':optical_figs['derived_display_values'],'annotations':optical_figs['annotations'],'note':'Original JSON numeric tokens remain strings; null means an absent finite-window statistic. All measured ordinates are selections from frozen evidence or completed author-written post-baseline reductions. The separately recorded L^-3 curve is an analytic benchmark anchored at one data point, not a fit. Schematic coordinates, category spacing, threshold/reference lines and tick positions are labels, not measured data.'}
    (out/'FIGURE_DATA.json').write_text(json.dumps(data,indent=2)+'\n')
    manifest={'renderer_sha256':sha(Path(__file__)),'inputs':inputs,'outputs':outputs,'data_sha256':sha(out/'FIGURE_DATA.json'),'schematics':schematic,'option_b_figures':{k:v for k,v in optical_figs.items() if k not in ['numbers','derived_display_values','annotations']}}
    (out/'FIGURE_MANIFEST.json').write_text(json.dumps(manifest,indent=2)+'\n')
if __name__=='__main__':main()
