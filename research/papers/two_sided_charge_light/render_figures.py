#!/usr/bin/env python3
"""Plot frozen scalars only. No evolutions, root solves, fits or solver imports.

Run under the supplied memory/zero-swap guard. Every plotted source scalar is
exported literally, with its JSON pointer, before any numeric validity check.
Lines join saved observations; they do not represent additional evaluations.
"""
import argparse, hashlib, json, os
from pathlib import Path

def sha(path): return hashlib.sha256(path.read_bytes()).hexdigest()
def main():
    p=argparse.ArgumentParser();p.add_argument('--input',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args()
    root=a.input.resolve();out=a.output.resolve();out.mkdir(parents=True,exist_ok=True)
    os.environ['MPLCONFIGDIR']=str(root/'_scratch/mpl-cache')
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import numpy as np
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'axes.spines.top':False,'axes.spines.right':False,'axes.labelsize':11,'axes.titlesize':11,'legend.fontsize':9,'pdf.fonttype':42,'ps.fonttype':42,'savefig.bbox':'tight'})
    colors=['#126782','#c05d20','#6b4897','#287c56'];records=[];inputs={};outputs=[]
    base='evidence/research/pde_ledger_v3/_measurements/'
    def load(name):
        path=root/('calculations/b1_results.json' if name=='b1' else base+name+'.json');inputs[str(path.relative_to(root))]=sha(path)
        return json.loads(path.read_text(),parse_float=str,parse_int=str)
    def get(name,array,match,field,units='box units',stat='saved sample'):
        d=load(name);rows=d[array];hits=[i for i,r in enumerate(rows) if all(str(r.get(k))==str(v) for k,v in match.items())]
        if len(hits)!=1:raise ValueError((name,match,hits))
        i=hits[0];v=rows[i]
        for part in field.split('/'):v=v[int(part)] if isinstance(v,list) else v[part]
        rec={'source':('calculations/b1_results.json' if name=='b1' else base+name+'.json'),'selector':'/'+array+'/'+str(i)+'/'+field,'original_literal':v,'units':units,'preparation':match,'statistic_window':stat}
        records.append(rec);print(json.dumps(rec),flush=True)
        if v is None:return None
        f=float(v)
        if not np.isfinite(f):raise ValueError('nonfinite saved value (already emitted)')
        return f
    def save(fig,name,rule):
        path=out/(name+'.pdf');fig.savefig(path,metadata={'Creator':'Paper 2 frozen-data renderer','CreationDate':None,'ModDate':None});plt.close(fig)
        outputs.append({'path':path.name,'sha256':sha(path),'selection_rule':rule})
    S1='charge_light_stage1_discriminators';S2='charge_light_stage2_summary_closeout';SH='charge_light_stage2_sharp_summary'
    fig,ax=plt.subplots(1,3,figsize=(10.4,3.1),layout='constrained')
    for i,(protocol,label) in enumerate([('A_open_transfer','Open\nattached'),('B_closed_loop_refined','Closed\nloop'),('C_mismatch_01_refined','1%\nmismatch')]):
        v=get(S1,'lattice_summaries',{'protocol':protocol},'post_E_zero','lattice energy','post-drive time mean')
        ax[0].scatter(i,v,color=colors[i],s=45,zorder=3)
    ax[0].set(yscale='log',xticks=range(3),xticklabels=['Open\nattached','Closed\nloop','1%\nmismatch'],ylabel='Bare-null energy (lattice units)',title='(a) Attachment changes',ylim=(1e-40,1e-8));ax[0].text(1,2e-38,'roundoff',ha='center',va='bottom',fontsize=9)
    eps=[];rat=[]
    for i in range(3):
        eps.append(get(S1,'comparisons',{'test':'mismatch_scaling'},'epsilon/'+str(i),'dimensionless','prescribed mismatch'))
        rat.append(get(S1,'comparisons',{'test':'mismatch_scaling'},'Ezero_over_Etransverse/'+str(i),'dimensionless','post-drive mean energy ratio'))
    ax[1].loglog(eps,rat,'o-',color=colors[1]);ax[1].set(xlabel='Imposed mismatch',ylabel='Null / transverse energy',title='(b) Closure mismatch')
    for i,(prot,label) in enumerate([('M1_symmetric','Symmetric'),('M2_single_spring','Single spring')]):
        for fld,delta,marker,col in [('post_E_zero',-.12,'o',colors[0]),('post_E_gapped',.12,'s',colors[1])]:
            v=get(S2,'rows',{'test':'lattice_summary','name':'monopole','protocol':prot},fld,'lattice energy','post-hop time mean')
            ax[2].scatter(i+delta,v,marker=marker,color=col,s=40,label=('Bare null' if fld=='post_E_zero' else 'Gapped') if i==0 else None)
    ax[2].set(yscale='log',xticks=[0,1],xticklabels=['Symmetric','Single spring'],ylabel='Modal energy (lattice units)',title='(c) Rest-offset transport',ylim=(1e-38,1e-12));ax[2].legend(loc='center right');ax[2].text(.5,7e-36,'null: roundoff',ha='center',fontsize=9)
    save(fig,'transport','Exact named post-drive/post-hop summaries. Different preparations have independent energy budgets; heights across panels are not efficiency comparisons. No fit is recomputed.')
    fig,ax=plt.subplots(1,2,figsize=(9.5,3.35),layout='constrained')
    for case,body,label,col,style in [('e1',0,'Attraction, body 1',colors[0],'-'),('e1',1,'Attraction, body 2',colors[1],'-'),('e2',0,'Repulsion',colors[2],'--')]:
        name='charge_light_stage2_em_'+case;ts=[r['t'] for r in load(name)['rows'] if r['test']=='sample']
        ys=[get(name,'rows',{'test':'sample','t':t},'radial_over_frozen/'+str(body),'dimensionless','acceleration / frozen-partner dressed comparator') for t in ts]
        ax[0].plot([float(t) for t in ts],ys,style,color=col,label=label)
    ax[0].axhline(1,color='0.6',lw=.7);ax[0].axvspan(8,14,color='0.8',alpha=.35);ax[0].axvline(20,color='0.5',ls=':',lw=.8)
    ax[0].set(xlabel='Substrate time',ylabel='Acceleration / dressed comparator',title='(a) Causal field dressing');ax[0].legend()
    ts=[r['t'] for r in load(S2)['rows'] if r['test']=='magnetic_comparison']
    ys=[get(S2,'rows',{'test':'magnetic_comparison','t':t},'turnon_over_instantaneous_Darwin/0','dimensionless','causal B(0)=0 startup sample') for t in ts]
    ax[1].plot([float(t) for t in ts],ys,'o-',color=colors[1]);ax[1].axhline(1,color='0.6',lw=.7);ax[1].axvline(20,color='0.5',ls=':',lw=.8)
    ax[1].set(xlabel='Substrate time',ylabel='Magnetic force / Darwin comparator',title='(b) Causal startup pulse')
    save(fig,'causal_em','All saved one-unit samples for acceleration; all magnetic_comparison rows for turn-on. Shading marks the declared 8–14 window, vertical lines the initial partner crossing time. No smoothing.')
    fig,ax=plt.subplots(1,2,figsize=(10.2,3.9),layout='constrained')
    cases=[('E1',1),('E1',2),('E2',1)]
    for field,restored,label,col,marker,offset in [('LW_rescaled_box_mean','restored_box_mean','Box-rescaled',colors[0],'o',-.15),('LW_frozen_images_mean','restored_source_frozen_images_mean','Frozen images',colors[2],'^',.15)]:
        raw=[get(S2,'closeout_LW_rows',{'test':'LW_window','name':nm,'body':body},field,'dimensionless','arithmetic mean of t=24,...,30') for nm,body in cases]
        fixed=[get('b1','rows',{'test':'window','case':nm,'body':body,'window_name':'late'},restored,'dimensionless','arithmetic mean of t=24,...,30; measured uniform E restored in denominator') for nm,body in cases]
        x=np.arange(3)+offset
        for xx,yy,zz in zip(x,raw,fixed):ax[0].plot([xx,xx],[yy,zz],color=col,lw=.9,zorder=1)
        ax[0].scatter(x,raw,facecolors='white',edgecolors=col,marker=marker,s=42,label=label+', raw',zorder=4)
        ax[0].scatter(x,fixed,color=col,marker=marker,s=25,label=label+', uniform E restored',zorder=5)
    mass=[get(S2,'closeout_LW_rows',{'test':'LW_window','name':nm,'body':body},'LW_gamma3_mean','dimensionless','arithmetic mean of t=24,...,30') for nm,body in cases]
    ax[0].scatter(np.arange(3),mass,color=colors[1],marker='s',s=22,label='Longitudinal mass, raw')
    ax[0].axhline(1,color='0.6',lw=.7);ax[0].set(xticks=[0,1,2],xticklabels=['Attraction 1','Attraction 2','Repulsion'],ylabel='Acceleration / approximate comparator',title='(a) Uniform-field cancellation exposed',ylim=(.945,1.10));ax[0].legend(loc='upper right',fontsize=8,framealpha=.95)
    for name,label,col in [('charge_light_stage2_em_e1','Attraction',colors[0]),('charge_light_stage2_em_e2','Repulsion',colors[2])]:
        ts=[r['t'] for r in load(name)['rows'] if r['test']=='sample'];ys=[get(name,'rows',{'test':'sample','t':t},'uniform_E/0','EM electric-field units','retained k=0 electric field') for t in ts]
        ax[1].plot([float(t) for t in ts],ys,label=label,color=col)
    ax[1].ticklabel_format(axis='y',style='sci',scilimits=(0,0));ax[1].set(xlabel='Substrate time',ylabel='Uniform electric field, x component',title='(b) Omitted uniform field');ax[1].legend()
    save(fig,'retardation','All original LW_window alternatives retained; measured uniform-field-restored means selected from calculations/b1_results.json accompany raw box and source-frozen-image points. E2 uniform E is zero. No new retarded solve, fit or analytic self-image correction is plotted.')
    fig,ax=plt.subplots(1,2,figsize=(9.5,3.35),layout='constrained')
    for i,(nm,label) in enumerate([('sharp_thin','Thin'),('sharp_thin_refine','Thin, refined'),('sharp_thick','Thick')]):
        y=get(SH,'rows',{'test':'sharp_delay','name':nm},'half_input_delay','substrate-time units','half-input detector time minus uniform reference')
        ref=get(SH,'rows',{'test':'sharp_delay','name':nm},'continuum_delay','substrate-time units','fixed continuum comparison')
        ax[0].scatter(i,y,color=colors[0],label='Sharp fitted cells' if i==0 else None,zorder=3);ax[0].scatter(i,ref,marker='_',s=260,color='black',label='Fixed continuum' if i==0 else None)
    for i,nm in enumerate(['guided_thin','guided_thin_refine']):
        y=get(S2,'rows',{'test':'guided_comparison','name':nm},'half_input_flux_delay','substrate-time units','graded negative-control half-input delay')
        ax[0].scatter(i,y,marker='x',s=55,color=colors[1],label='Graded Cartesian' if i==0 else None)
    get(S2,'rows',{'test':'guided_comparison','name':'guided_thick'},'half_input_flux_delay','substrate-time units','not reached in finite window')
    ax[0].text(1.6,3300,'Graded thick:\nhalf-input arrival\nnot reached',ha='center',fontsize=9,color=colors[1]);ax[0].axhline(0,color='0.7',lw=.7)
    ax[0].set(xticks=[0,1,2],xticklabels=['Thin','Thin, refined','Thick'],ylabel='Delay (substrate time)',title='(a) Successful and failed controls');ax[0].legend(loc='upper right',fontsize=9)
    for field,label,marker,col in [('centroid_fit_speed','Saved packet-centroid fit','o',colors[0]),('discrete_group_speed','Discrete center-frequency speed','s',colors[1]),('analytic_group_speed','Continuum group speed','_', 'black')]:
        ys=[get(SH,'rows',{'test':'sharp_run','name':nm},field,'guide speed','saved uniform-guide statistic') for nm in ['sharp_uniform','sharp_uniform_refine']]
        ax[1].plot([0,1],ys,marker=marker,color=col,label=label)
    ax[1].set(xticks=[0,1],xticklabels=['Primary','Joint refinement'],ylabel='Speed (guide units)',title='(b) Two resolutions');ax[1].legend(loc='lower right',fontsize=9)
    save(fig,'guided_interface','All three sharp-delay rows; both failed thinning controls and the missing thickening arrival are retained. Uniform-guide speeds use the two prescribed resolutions. Connecting lines do not extrapolate a continuum limit.')
    fig,ax=plt.subplots(1,2,figsize=(9.5,3.2),layout='constrained')
    name='charge_light_stage1_bulk';ratios=[r['ratio'] for r in load(name)['rows'] if r['test']=='guided']
    for fld,label,col in [('c_ph','Phase',colors[0]),('c_g','Group',colors[1])]:
        ys=[get(name,'rows',{'test':'guided','ratio':r},fld,'guide speed','continuum guided branch') for r in ratios]
        ax[0].semilogx([float(r) for r in ratios],ys,'o-',color=col,label=label)
    ax[0].set(xlabel=r'$\omega/\omega_0$',ylabel='Speed (guide units)',title='(a) Dispersion retained');ax[0].legend()
    for drag,col in [('1e-08',colors[0]),('1e-06',colors[1]),('0.0001',colors[2])]:
        ys=[get(name,'rows',{'test':'loss_control','ratio':r,'D_over_Iomega0':drag},'power_log_loss_per_wavelength','dimensionless','saved dissipative branch control') for r in ratios]
        ax[1].loglog([float(r) for r in ratios],ys,'o-',color=col,label=drag)
    ax[1].set(xlabel=r'$\omega/\omega_0$',ylabel='Log power loss per wavelength',title='(b) Local damping at low frequency');ax[1].legend(title=r'$\gamma_b/(I_b\omega_0)$')
    save(fig,'bulk_response','All six guided frequency samples and all eighteen existing loss controls. No additional root evaluation; curves connect saved points only.')
    (out/'FIGURE_DATA.json').write_text(json.dumps({'source_root':'..','numbers':records,'note':'Original JSON numeric tokens are preserved as strings; null means no finite-window arrival. All plotted ordinates are direct selections, including author-written B1 saved-data reductions with their own frozen-input hashes. Plot abscissa category positions and reference lines are labels, not new data.'},indent=2)+'\n')
    (out/'FIGURE_MANIFEST.json').write_text(json.dumps({'renderer_sha256':sha(Path(__file__)),'inputs':inputs,'outputs':outputs,'data_sha256':sha(out/'FIGURE_DATA.json')},indent=2)+'\n')
if __name__=='__main__':main()
