#!/usr/bin/env python3
"""Summarize and plot preserved results at the mandatory implementation stop.

No loop integral, CAS derivation, spectrum, or root search is replayed here.
"""
import argparse,json,re
from pathlib import Path
import mpmath as mp
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def main():
    p=argparse.ArgumentParser();p.add_argument('--data',type=Path,required=True);p.add_argument('--output',type=Path,required=True);p.add_argument('--figure',type=Path,required=True);a=p.parse_args();mp.mp.dps=90;out={}
    def read(name):return json.loads((a.data/(name+'.json')).read_text())
    def emit(k,v):
        out[k]=v;a.output.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
    def number(x):return mp.mpf(re.sub(r'`[0-9.]*','',x).replace('*^','e'))
    def complex_number(x):return mp.mpc(x['real'],x['imag'])
    parent=read('parent_audit_sympy');tensor=read('tensor_compare');axis=read('euclidean_analytic');boundary=read('r2_boundary_audit');outer=read('r2_outer');sharp=read('sharp_analytic')
    emit('dimension_residuals',parent['dimensional_residuals'])
    emit('independent_CAS',{'tensor_difference_entries':{spin:[v for row in tensor['direct_tensor_'+spin]['difference'] for v in row] for spin in ['scalar','Dirac','Maxwell']},'BV':tensor['lexical_mapping']['preserved_completed_BV_comparisons'],'message_records':tensor['Wolfram_message_records']})
    axis_rows={k:v for k,v in axis.items() if k.endswith('_axis')};roots={k:v for k,v in axis.items() if k.endswith('_roots')}
    emit('Euclidean_4D',{'preparations':len(axis_rows),'points_per_preparation':sorted(set(len(v['rows']) for v in axis_rows.values())),'working_dps':70,'root_records':roots,'root_count_scope':'Sign-crossing roots refined from the full analytic kernel; axis scans alone do not exclude tangencies or complex zeros. The earlier double-precision pilot is preserved but is superseded for UV numerical claims.'})
    differences=[]
    for key,row in boundary.items():
        for comparison in row.get('limit_comparisons',[]):
            for side in ['upper_differences','lower_differences']:
                for ch,value in enumerate(comparison[side]):differences.append((comparison['epsilon'],abs(complex_number(value)),key,side,ch))
    emit('boundary_comparison',{'maximum_absolute_difference_by_epsilon':{eps:mp.nstr(max(v[1] for v in differences if v[0]==eps),70) for eps in sorted(set(v[0] for v in differences))},'number_of_component_differences':len(differences),'scope':'One-sided complex evaluation compared with exact cut-bank formulas; this is not an interior pole census.'})
    unique={k:v for k,v in outer.items() if isinstance(v,dict) and 'exterior_certificate' in v};duplicate={k:v for k,v in outer.items() if isinstance(v,dict) and 'identical_to' in v}
    emit('R2_exterior',{'unique_records':len(unique),'identical_sheet_records':len(duplicate),'missing_exterior_certificates':[k for k,v in unique.items() if v['exterior_certificate'] is None],'maximum_exterior_radius':max((mp.mpf(v['exterior_certificate']['R']) for v in unique.values() if v['exterior_certificate']),default=mp.mpf(0)).__str__(),'interior_count':'Unfinished; the interval-conjugation exception occurred before any winding count.'})
    r3={};tokens=['0p1','0p01','0p001']
    for token in tokens:
        data=read('r3_kernel_bounds_eps'+token);brackets=read('r3_brackets_eps'+token);r3[token]=data
        emit('R3_'+token,{'scope':data['coverage'],'tail_N20':data['tail_moment_enclosure_N20'],'tail_N40':data['tail_moment_enclosure_N40'],'tail_N80':data['tail_moment_enclosure_N80'],'massless_scalar_EH_mesh_enclosures':{str(n):data['smooth_Pop-S0_m0_N'+str(n)]['A_over_hkappa2_enclosure'] for n in [128,256,512,1024]},'node_count_discrepancies':{k:v for k,v in brackets.items() if 'node_count_discrepancies' in k},'qualification':'Variational operator enclosures and an analytic infinite tail, with separate floating quadrature error estimates. Not a uniform interval quadrature certificate or a complex-plane KK census.'})
    p2records=[]
    for token in ['0','0p1','1','10']:
        py=read('portal_p2_m'+token);wl=read('portal_verify_p2_m'+token)
        for key,w in wl.items():
            if not (key.startswith('PV_') or key.startswith('PT_')) or 'speed_coefficient' not in w:continue
            saved=py[key+'_dps60'];sign=-1 if key.startswith('PT_') else 1;left=sign*mp.mpf(saved['speed_coefficient']);right=number(w['speed_coefficient']);bound_left=mp.mpf(saved['g_bound_one_loop']);bound_right=number(w['g_bound_one_loop'])
            row={'mass_token':token,'case':key,'saved_Python_coefficient':saved['speed_coefficient'],'physical_sign_multiplier':sign,'physical_coefficient':mp.nstr(left,70),'independent_Wolfram_coefficient':mp.nstr(right,80),'absolute_difference':mp.nstr(abs(left-right),70),'relative_difference':mp.nstr(abs((left-right)/right),70),'g_bound_saved_60_digits':saved['g_bound_one_loop'],'g_bound_Wolfram':mp.nstr(bound_right,80),'bound_difference':mp.nstr(abs(bound_left-bound_right),70),'Wolfram_kernel_messages':wl.get('kernel_messages')}
            p2records.append(row);emit('P2_'+token+'_'+key,row)
    emit('P2_summary',{'compared_cases':len(p2records),'maximum_absolute_coefficient_difference':mp.nstr(max(mp.mpf(r['absolute_difference']) for r in p2records),70),'maximum_relative_coefficient_difference':mp.nstr(max(mp.mpf(r['relative_difference']) for r in p2records),70),'bound_scope':'Leading one-loop estimates; a boundary exceeding perturbative coupling is not a higher-order decoupling claim. PT physical sign is the authorized exact negation of preserved positive-integral data.'})
    emit('sharp_obstruction',read('sharp_retarded_obstruction'))
    # Raw comparison operands have been emitted before any consistency summary.
    emit('consistency_summary',{'tensor_nonzero_entries':{s:[v for row in tensor['direct_tensor_'+s]['difference'] for v in row if v!='0'] for s in ['scalar','Dirac','Maxwell']},'stage_complete':False,'stop':'Second resumed implementation failure: SymPy ff alias parser and mpmath interval conjugation. Active P1 also has a Wolfram NIntegrate::eincr message; no clean P1 result is claimed.'})
    plt.rcParams.update({'font.size':11,'axes.titlesize':12,'axes.labelsize':11,'figure.facecolor':'white','axes.spines.top':False,'axes.spines.right':False})
    fig,axs=plt.subplots(2,2,figsize=(14,9),layout='constrained');colors=['#2369a5','#cd6234','#458b62','#805eaa']
    ax=axs[0,0]
    for reg,color,label in zip(['R1','R2a','R2b2','R2b3'],colors,['Sharp','3-field PV','Smooth n=2','Smooth n=3']):
        rows=axis[reg+'_Pop-PathB_axis']['rows'];q=np.array([float(v['Q2_over_Lambda2']) for v in rows]);y=np.array([float(v['K2_E_over_hLambda4']['real']) for v in rows])/q
        ax.plot(q,y,label=label,color=color,lw=1.7)
    ax.axhline(0,color='#777777',lw=.6);ax.set_xscale('log');ax.set_yscale('symlog',linthresh=.01);ax.set_xlabel(r'$Q^2/\Lambda^2$');ax.set_ylabel(r'$K_{2,E}/(h\Lambda^2 Q^2)$');ax.set_title('PathB population: measured Euclidean spin-2 kernel');ax.legend(fontsize=9,ncol=2);ax.grid(alpha=.17)
    ax=axs[0,1];pole_rows=[sharp['root_seed_'+str(n)] for n in range(6)];x=[float(v['z']['real']) for v in pole_rows];y=[float(v['z']['imag']) for v in pole_rows]
    ax.scatter(x,y,s=42,marker='x',color=colors[1]);
    for j,(xx,yy) in enumerate(zip(x,y)):ax.annotate(str(j),(xx,yy),xytext=(6,1),textcoords='offset points',fontsize=9)
    ax.set_xlabel(r'$\mathrm{Re}(z)/\Lambda^2$');ax.set_ylabel(r'$\mathrm{Im}(z)/\Lambda^2$');ax.set_title('Sharp, massless minimal scalar: six physical-sheet poles');ax.grid(alpha=.17);ax.text(.03,.96,'Upper-half-plane samples\nInfinite sequence proved separately',transform=ax.transAxes,va='top',fontsize=9)
    ax=axs[1,0];meshes=np.array([128,256,512,1024])
    for token,label,color in zip(tokens,['0.1','0.01','0.001'],colors):
        bands=np.array([r3[token]['smooth_Pop-S0_m0_N'+str(n)]['A_over_hkappa2_enclosure'] for n in meshes]);ax.fill_between(meshes,bands[:,0],bands[:,1],alpha=.15,color=color);ax.plot(meshes,bands[:,0],color=color,lw=1,label=r'$\epsilon='+label+'$');ax.plot(meshes,bands[:,1],color=color,lw=1)
    ax.set_xscale('log',base=2);ax.set_xticks(meshes,[str(n) for n in meshes]);ax.set_xlabel('Comparison-potential cells');ax.set_ylabel(r'$A/(h\kappa^2)$');ax.set_title('Bilayer smooth window: scalar EH mesh enclosures');ax.legend(fontsize=9);ax.grid(alpha=.17)
    ax=axs[1,1]
    pairs=['PV_20_40','PV_40_80','PV_80_160','PV_160_320'];xx=np.arange(4)
    for token,label,color in zip(['0','0p1','1','10'],['0','0.1','1','10'],colors):
        vals=[float(next(v['g_bound_Wolfram'] for v in p2records if v['mass_token']==token and v['case']==pair)) for pair in pairs];ax.plot(xx,vals,'o-',color=color,lw=1.5,label=r'$M/\Lambda='+label+'$')
    ax.set_yscale('log');ax.set_xticks(xx,['20,40','40,80','80,160','160,320']);ax.set_xlabel(r'PV masses / $\Lambda$');ax.set_ylabel(r'One-loop boundary on $|g_{\rm bulk}|$');ax.set_title('P2 photon portal: independently compared PV bounds');ax.legend(fontsize=9,ncol=2);ax.grid(alpha=.17)
    fig.suptitle('Stage A1 partial results — global census and time-domain coverage incomplete',fontsize=15)
    fig.savefig(a.figure,dpi=160);plt.close(fig)
    emit('figure',{'path':str(a.figure),'source':'Preserved measurements only; no physics calculation replayed.','visual_inspection':'pending'})


if __name__=='__main__':main()
