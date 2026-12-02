#!/usr/bin/env python3
"""Read saved B1 calculations, emit validation/provenance quantities, render summary."""
import argparse,hashlib,json
from pathlib import Path
import numpy as np
import sympy as s
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def main():
    ap=argparse.ArgumentParser();ap.add_argument('--input',type=Path,required=True);ap.add_argument('--output',type=Path,required=True)
    args=ap.parse_args();cfg=json.loads(args.input.read_text())
    sources={key:json.loads(Path(cfg[key]).read_text()) for key in ['foundations','covariant','sqed','metric']}
    f,g,e,m=[sources[key] for key in ['foundations','covariant','sqed','metric']]
    validation={
      'dimensions_count':len(f['dimensions']['terms']),
      'dimension_residuals':[row['residual'] for row in f['dimensions']['terms']],
      'sqed_sharp_mass_surface_max_abs':max(abs(row['photon_mass_surface_residual']) for row in e['numerical']),
      'sqed_pv_mass_surface_max_abs':max(abs(row['mass_surface_residual']) for row in e['pv_photon_determinants']),
      'sqed_sharp_shift_refinement_max_abs':max(value for row in e['numerical'] for value in row['shift_refinement_abs_change'].values()),
      'sqed_pv_shift_refinement_max_abs':max(value for row in e['pv_photon_determinants'] for regulator in row['scalar_regulators'] for value in regulator['shift_refinement_abs_change'].values()),
      'sqed_fd':e['direct_parent_vertex_checks'],'metric_fd':m['finite_difference_vertex_checks']}
    finite_differences=[];relative=[]
    for row in m['numerical']:
        for prescription in ['normal','coordinate']:
            for pair,entries in row['refined'][prescription].items():
                if pair=='TT_speed_squared_ratio':continue
                for key,record in entries.items():
                    val=record['full_value'];coarse=row['coarse'][prescription][pair][key]['full_value']
                    if val is not None and coarse is not None:
                        finite_differences.append(abs(val-coarse))
                        if val!=0:relative.append(abs((val-coarse)/val))
    validation.update(metric_finite_coefficient_refinement_max_abs=max(finite_differences),metric_finite_coefficient_refinement_max_relative=max(relative))
    sharp=[{'case':row['parameters'],'cut':row['Lambda_cut_over_Lambda'],
       'delta_cPhi2':row['refined']['delta_cPhi2'],'delta_cA2':row['refined']['delta_cA2'],
       'difference':row['refined']['difference'],'Pi_A_zero':row['refined']['A']['mass']} for row in e['numerical'] if row['Lambda_cut_over_Lambda']==1]
    tt=[{'parameters':row['parameters'],'Pi_zero':row['refined']['normal']['TT,TT']['mass']['full_value'],
       'Zt':row['refined']['normal']['TT,TT']['omega2']['full_value'],'Zs':row['refined']['normal']['TT,TT']['k2']['full_value'],
       'ratio':row['refined']['normal']['TT_speed_squared_ratio']} for row in m['numerical']]
    blocks={};divergences={}
    names=['00','0z','zz','perp']
    example=next(row for row in m['numerical'] if row['parameters']=={'alpha':1,'mu':.2,'cut':1})
    for prescription in ['coordinate','normal']:
        blocks[prescription]={};divergences[prescription]=[]
        for key in ['mass','omega2','omega_k','k2']:
            matrix=[]
            for i,a in enumerate(names):
                row=[]
                for j,b in enumerate(names):
                    pair=','.join([a,b] if i<=j else [b,a]);entry=example['refined'][prescription][pair][key]
                    row.append(entry['full_value'])
                    if i<=j and entry['full_value'] is None:
                        divergences[prescription].append({'pair':pair,'coefficient':key,'contact':m['blocks'][prescription]['entries'][pair]['coefficients'][key]['contact'],
                            'radially_integrated_nu_polynomial':entry['nu_polynomial_radially_integrated']})
                matrix.append(row)
            blocks[prescription][key]=matrix
    differences={pair:{key:value for key,value in entries.items() if value['integrand']!='0'} for pair,entries in m['differences'].items()}
    differences={pair:value for pair,value in differences.items() if value}
    # Derive the PV mass boundary asymptote from the already computed surface formula.
    z,mu,M1,M2=s.symbols('z mu M1 M2',positive=True)
    c1,c2=s.symbols('c1 c2');sol=s.solve([1+c1+c2,mu**2+c1*M1**2+c2*M2**2],(c1,c2))
    weights=[1,sol[c1],sol[c2]];masses=[mu,M1,M2];series={}
    for al in [0,1,2]:
        surface=lambda mass:2*(z**2+2*al)/(3*z**3*s.sqrt(al+z*z+mass*mass*z**4)) if al else 2/(3*z*z*s.sqrt(1+mass*mass*z*z))
        order=8 if al else 5
        expression=s.factor(sum(weight*s.series(surface(mass),z,0,order).removeO() for weight,mass in zip(weights,masses)))
        series[str(al)]={'variable':'z=Lambda/Lambda_cut','surface_series':str(expression),'limit':str(s.limit(expression,z,0,dir='+'))}
    out={'base_commit':cfg['base_commit'],'status':'REQUESTED_CALCULATIONS_COMPLETED_WITH_REGULATOR_AND_DIVERGENCE_QUALIFICATIONS',
         'input_sha256':{key:hashlib.sha256(Path(cfg[key]).read_bytes()).hexdigest() for key in sources},
         'validation':validation,'sharp_Q1':sharp,'TT_table':tt,'metric_example_parameters':example['parameters'],
         'metric_matrices':blocks,'frequency_divergences':divergences,'prescription_differences':differences,
         'pv_boundary_asymptotes':series,'pv_weights':{str(key):str(value) for key,value in sol.items()},
         'pv_rows':e['pv_photon_determinants'],
         'scope':[
           'SQED shifts are off-shell derivative-expansion coefficients at omega=k=0 in the specified Coulomb gauge; not an on-shell charged-particle limiting-speed measurement.',
           'The user-specified transverse and instantaneous-Coulomb massive propagator differences are implemented literally. A full Lorentz-covariant massive-vector/Stueckelberg regulator action has not been derived from those two replacements.',
           'Sharp coordinate cutoff breaks gauge/diffeomorphism covariance; raw algebraic terms are not silently subtracted.',
           'Nonzero TT Pi(0), a nonstationary vacuum tadpole, and divergent scalar/shift entries prevent identifying the derivative ratio alone with a completed massless gravitational wave sector.',
           'PV mass boundary tends to zero analytically; finite-cutoff residuals and cancellation precision remain visible. Scalar PV shifts and scalar mass can retain regulator dependence or nonconvergence.',
           'Covariant configuration-space scalar measure is used for the metric determinant; divergent contacts are not assigned finite parts.'
         ]}
    args.output.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,sort_keys=True),flush=True)
    plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False})
    fig,axs=plt.subplots(2,3,figsize=(15.5,9.7),layout='constrained')
    ax=axs[0,0];xx=np.arange(len(sharp));width=.36
    ax.bar(xx-width/2,[row['delta_cPhi2'] for row in sharp],width,label='Scalar coefficient')
    ax.bar(xx+width/2,[row['delta_cA2'] for row in sharp],width,label='Photon coefficient')
    ax.set_xticks(xx,[row['case']['label'] for row in sharp]);ax.set_ylabel(r'$\delta c^2/c^2$ in units $\alpha_{\rm QED}/\pi$');ax.set_title('A  Sharp cutoff Q = 1; off-shell coefficients');ax.legend(fontsize=8)
    ax=axs[0,1]
    for case,color in [('1','C0'),('2b','C1')]:
        raw=[r for r in e['numerical'] if r['parameters']['label']==case];pv=[r for r in e['pv_photon_determinants'] if r['parameters']['label']==case]
        ax.loglog([r['Lambda_cut_over_Lambda'] for r in raw],[abs(r['refined']['A']['mass']) for r in raw],'o-',color=color,label=f'{case}: sharp')
        ax.loglog([r['Lambda_cut_over_Lambda'] for r in pv],[max(abs(r['refined']['boundary_surface']),1e-14) for r in pv],'s--',color=color,label=f'{case}: PV boundary')
    ax.set_xlabel(r'$Q=\Lambda_{\rm cut}/\Lambda$');ax.set_ylabel(r'$|\Pi_A(0)|/(\alpha_{\rm QED}/\pi)$');ax.set_title('B  Raw photon mass vs. PV boundary');ax.legend(fontsize=8)
    ax=axs[0,2]
    for case,color in [('1','C0'),('2b','C1'),('3','C2')]:
        rows=[r for r in e['pv_photon_determinants'] if r['parameters']['label']==case]
        for index,style in [(0,'o-'),(1,'s--')]:
            ax.loglog([r['Lambda_cut_over_Lambda'] for r in rows],[r['scalar_regulators'][index]['refined']['delta_cPhi2'] for r in rows],style,color=color,label=f'{case}: M_A={10 if index==0 else 20}')
    ax.set_xlabel(r'$Q$');ax.set_ylabel('PV scalar squared-speed coefficient');ax.set_title('C  PV mass and cutoff sensitivity');ax.legend(fontsize=8,ncol=2)
    ax=axs[1,0]
    for al in [0,.5,1,2]:
        rows=[r for r in tt if r['parameters']['alpha']==al]
        ax.loglog([r['parameters']['cut'] for r in rows],[r['ratio'] for r in rows],'o-',label=rf'$\alpha_s={al}$')
    ax.axhline(1,color='gray',ls=':',lw=1);ax.set_xlabel(r'$Q$');ax.set_ylabel(r'$Z_s^{(2)}/Z_t^{(2)}$');ax.set_title('D  TT derivative ratio; raw mass is nonzero');ax.legend(fontsize=8)
    ax=axs[1,1];ax.axis('off')
    ax.text(0,1,'E  Preferred-vector comparison',weight='bold',va='top',fontsize=12)
    ax.text(0,.88,'TT blocks agree exactly.\nDifferences involve the shift h₀z.\nAt αs = 0 both prescriptions coincide.\n\nCoordinate minus slice-normal contacts:\n  ΔΠ₀z,₀z(0): 10 αs q² / 3\n  ΔZs,₀z,₀z: αs\n\nTheir full ν integrals diverge.\nNo contact subtraction is made.\nFinite remainders are separately labeled.',va='top',linespacing=1.65)
    ax=axs[1,2];ax.axis('off')
    ax.text(0,1,'F  Completed baseline and checks',weight='bold',va='top',fontsize=12)
    ax.text(0,.88,'Four-form: ρgrav = ε − q ε′.\nFixed chemical constant does not\nautomatically cancel a loop shift.\n\nCovariant heat-kernel coefficient: R/6.\nFull metric gauge kernel: exact zero\nfor the covariant derivative baseline.\n\nSharp SQED mass / surface max error:\n'+f"  {validation['sqed_sharp_mass_surface_max_abs']:.3g}"+'\nMetric finite-coefficient refinement:\n'+f"  {validation['metric_finite_coefficient_refinement_max_relative']:.3g} max relative",va='top',linespacing=1.55)
    fig.suptitle('B1 — regulated one-loop results and explicit obstructions\nUnreviewed; no universal massless common-cone claim',fontsize=15)
    fig.savefig(cfg['figure'],dpi=180);plt.close(fig)


if __name__=='__main__':main()
