#!/usr/bin/env python3
"""Compute B1 result summaries, tables, and scientific figures from saved data."""
import argparse,json,resource
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

def enc(x):
    if isinstance(x,np.ndarray):return x.tolist()
    if isinstance(x,np.generic):return x.item()
    raise TypeError(type(x).__name__)

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--input',required=True,type=Path);ap.add_argument('--output',required=True,type=Path);ar=ap.parse_args();cfg=json.loads(ar.input.read_text())
    data={n:json.loads(Path('_scratch/path_b_b1/'+n+'.json').read_text()) for n in cfg['data_names']}
    law={}
    for name in ['checks','checks_remaining','checks_finish']:
        for x in data[name]['first_law']:law[(x['source'],x['index'])]=x
    for x in (data['parameter_checks']['rows']+data['parameter_secondary']['rows']):
        law[(x['request']['source'],x['request']['index'])]={'ratio':x['first_law_ratio'],'dQ_dw':x['dQ_dw'],'parameter':x['parameter']}
    rowsets={}
    mapping={
        'neutral_primary':['seed','neutral_down','neutral_up'],
        'neutral_secondary':['secondary_down','secondary_up'],
        'charged_primary':['charged_up','charged_core','charged_arc'],
        'charged_secondary':['secondary_charged_up','secondary_charged_core','secondary_charged_arc']}
    for label,names in mapping.items():
        rows=[];seen=set()
        for name in names:
            for i,x in enumerate(data[name]['rows']):
                if x['status']:continue
                key=(x['eta'],x['kind'],x['wp'],round(x['Q_hat'],5))
                if key in seen:continue
                seen.add(key)
                row={k:v for k,v in x.items() if k not in ['r','y']};row['source']=name;row['index']=i
                row['first_law']=law.get(('_scratch/path_b_b1/'+name+'.json',i))
                f=np.sqrt(np.asarray(x['y'])[2]**2+np.asarray(x['y'])[4]**2)
                row['total_f0']=float(f[0]);row['minimum_u']=float(np.min(np.asarray(x['y'])[0]));row['scalar_boundary_max']=float(max(abs(x['boundary'][0]-1),abs(x['boundary'][2]),abs(x['boundary'][4])))
                active=np.asarray(x['y'])[2];good=np.abs(active)>np.max(np.abs(active))*1e-8
                values=active[good];row['resolved_fplus_nodes']=int(np.count_nonzero(values[1:]*values[:-1]<0))
                rows.append(row)
        rowsets[label]=rows
    spec=[]
    for name in cfg['spectrum_names']:
        for st in data[name]['states']:
            key=(st['source']['source'],st['source']['index']);item={k:st[k] for k in ['source','eta','kind','w','N','R','newton_residual','profile_discrepancy_max','FD_integrals','BVP_integrals']}
            item['first_law']=law.get(key);item['channels']={}
            for ch,x in st['channels'].items():
                if ch=='opposite':
                    item['channels'][ch]={'max_abs_Im_Omega':x['max_abs_Im_Omega'],'lowest_signed_modes':x['lowest_signed_modes']}
                else:item['channels'][ch]={k:x[k] for k in ['lowest_positive_Omega2','negative_Omega2','complex_Omega2','numerical_zero_Omega2','phase_kernel_residual_max','minimum_nonzero_Omega2']}
            item['relative_E_discrepancy']=(st['FD_integrals']['E_hat']-st['BVP_integrals']['E_hat'])/st['BVP_integrals']['E_hat']
            item['relative_Q_discrepancy']=(st['FD_integrals']['Q_hat']-st['BVP_integrals']['Q_hat'])/st['BVP_integrals']['Q_hat']
            spec.append(item)
    turns={k:{j:v for j,v in x.items() if j!='state'}|{'state':{j:v for j,v in x['state'].items() if j not in ['r','y']}} for k,x in data['checks_finish']['turns'].items()}
    neutral=data['seed']['rows'][0];charged=data['charged_up']['rows'][0]
    pd={name:data[name]['measurement'] for name in cfg['pde_names']}
    # Compare PDE frequencies also with the finest available discretization.
    finest=data['spectrum_final']['states']
    for name,x in pd.items():
        row=data[name];kind='charged' if 'charged' in name else 'neutral';w=.99 if 'unstable' in name else .95
        match=next(st for st in finest if st['kind']==kind and st['w']==w)
        ch='breathing' if kind=='charged' else 'symmetric';omega=float(np.sqrt(abs(match['channels'][ch]['selected_Omega2'])))
        x['finest_linear_reference']=omega;x['relative_difference_to_finest']=(x['value']-omega)/omega
    allrows=sum(rowsets.values(),[]);ratios=[x['ratio'] for x in law.values()]
    extrema={'first_law_ratio_min':float(min(ratios)),'first_law_ratio_max':float(max(ratios)),
        'max_abs_relative_virial':float(max(abs(x['virial_relative']) for x in allrows)),
        'charged_max_abs_Gauss_ratio_minus_one':float(max(abs(x['gauss_flux_ratio']-1) for x in allrows if x['kind']=='charged')),
        'max_scalar_boundary_amplitude':float(max(x['scalar_boundary_max'] for x in allrows)),
        'max_resolved_radial_nodes':max(x['resolved_fplus_nodes'] for x in allrows)}
    boundaries=data['checks_finish']['boundary_checks'];conj={k:v for k,v in data['checks_finish']['charge_conjugation'].items() if k!='partner'}
    summary={'base_commit':cfg['base_commit'],'branch_counts':{k:len(v) for k,v in rowsets.items()},'branches':rowsets,
        'turns':turns,'extrema':extrema,'spectra':spec,'PDE':pd,'conjugation':conj,'boundary_checks':boundaries,
        'parameter_first_law':(data['parameter_checks']['rows']+data['parameter_secondary']['rows']),
        'partial':[{k:v for k,v in x.items() if k not in ['r','y']} for x in data['partial']['rows']],
        'boxes':[{k:v for k,v in x.items() if k not in ['r','y']} for x in data['boxes']['rows']]}
    summary['returned_branch_slope_comparison']=[{'eta':x['eta'],'w':x['w'],'N':x['N'],'R':x['R'],
        'dQ_dw':x['first_law']['dQ_dw'] if x['first_law'] else None,
        'negative_count':len(x['channels']['breathing']['negative_Omega2']),
        'complex_count':len(x['channels']['breathing']['complex_Omega2']),
        'lowest_nonzero_Omega2':x['channels']['breathing']['minimum_nonzero_Omega2']}
        for x in spec if x['kind']=='charged' and 'arc' in x['source']['source'] and x['w']>.98]
    ar.output.write_text(json.dumps(summary,default=enc,indent=2)+'\n')
    # All numerical summaries precede any presentation/validity checks.
    print(json.dumps({'summary':summary},default=enc),flush=True)
    def fmt(v):
        if v is None:return '—'
        if isinstance(v,str):return v
        return f'{v:.10g}'
    def table(headers,rows):
        return '\n'.join(['| '+' | '.join(headers)+' |','|'+'|'.join(['---']*len(headers))+'|']+['| '+' | '.join(fmt(x) for x in row)+' |' for row in rows])+'\n'
    sections=['\n## Computed results\n\nTables show ten significant digits for readability; the result data retains the full float64 values. No decimal is an imposed target.\n']
    sections.append('### Dimensional residuals\n'+table(['quantity','target class','residual (M,L,T,Q)'],[(k,v['target_group'],str(v['residual'])) for k,v in data['foundations']['dimensions']['rows'].items()]))
    sections.append('Invalid controls:\n'+table(['invalid expression','residual'],[(k,str(v['residual'])) for k,v in data['foundations']['dimensions']['deliberately_invalid_controls'].items()]))
    for label,rows in rowsets.items():
        selected=[x for x in rows if 'arc' not in x['source'] or x['first_law'] is not None]
        sections.append('### '+label.replace('_',' ')+'\n')
        headers=['w+','u0','f0 total','a0','Rrms','Rwall','Qhat','Ehat','Ehat/Qhat','fEM','virial/E','first-law ratio']
        sections.append(table(headers,[(x['wp'],x['u0'],x['total_f0'],x['a0'],x['R_rms'],x['R_wall'],x['Q_hat'],x['E_hat'],x['E_over_Q_hat'],x['f_EM'],x['virial_relative'],x['first_law']['ratio'] if x['first_law'] else None) for x in selected]))
        sections.append('Energy decomposition (both electric terms retained):\n'+table(['w+','Qhat','Igrad','Ipot','Ikin','IE box','IE tail','Gauss ratio','virial without tail'],[(x['wp'],x['Q_hat'],x['I_grad'],x['I_pot'],x['I_kin'],x['I_E_box'],x['I_E_tail'],x['gauss_flux_ratio'] if x['kind']=='charged' else 'not conditioned at net zero',x['virial_without_tail']) for x in selected]))
    sections.append('### Turns of the connected charged family\n'+table(['turn','eta','w+','alpha','f+(0)','Qhat','Ehat','fEM'],[(k,x['state']['eta'],x['state']['wp'],x['state']['alpha'],x['state']['fp0'],x['state']['Q_hat'],x['state']['E_hat'],x['state']['f_EM']) for k,x in turns.items()]))
    sections.append('The frequency minima are folds of the connected charged solution curve. The coupling maximum is local to the connected nodeless family at w+=0.75; it is not a universal no-solution theorem. The arc continuation ends at its declared sampled upper frequency, not at a proved existence endpoint.\n')
    sections.append('### Intermediate charge and charge conjugation\n'+table(['w+','w-','Qhat+','Qhat-','fEM','Ehat'],[(x['wp'],x['wm'],x['Qp_hat'],x['Qm_hat'],x['f_EM'],x['E_hat']) for x in data['partial']['rows']]))
    sections.append('Conjugation: `'+json.dumps(conj)+'`.\n')
    sections.append(table(['preparation','parameter','first-law ratio'],[(x['kind']+' w='+str(x['w']),x['parameter'],x['first_law_ratio']) for x in (data['parameter_checks']['rows']+data['parameter_secondary']['rows'])]))
    sections.append('### Box convergence and non-telescoping stress closure\n'+table(['kind','R','Ehat','Qhat','u0','f+(0)','IE box','IE tail','virial full','virial no tail'],[(x['kind'],x['R'],x['E_hat'],x['Q_hat'],x['u0'],x['fp0'],x['I_E_box'],x['I_E_tail'],x['virial_full'],x['virial_without_tail']) for x in data['boxes']['rows']]))
    sections.append(table(['source','direct stress divergence max','trace integral','surface stress','tail from flux','tail from charge'],[(x['source'],x['stress_divergence_by_profile_differentiation_max_interior'],x['integrated_trace_box'],x['surface_4piR3Trr'],x['analytic_tail_from_flux'],x['tail_from_volume_charge']) for x in boundaries]))
    sections.append('### Independent finite-difference Newton convergence\n'+table(['kind','w','N','R','max du','max df','max da','relative dE','relative dQ','Newton residual'],[(x['kind'],x['w'],x['N'],x['R'],x['profile_discrepancy_max']['u'],x['profile_discrepancy_max']['f'],x['profile_discrepancy_max']['a'],x['relative_E_discrepancy'],x['relative_Q_discrepancy'],x['newton_residual']) for x in spec if x['w']==.75 and x['N'] in [256,512,1024]]))
    sections.append('### Full discrete spherical spectra\nAll eigenvalues are retained in the result data. This table reports the lowest nonzero squared frequency, the number of resolved negative and complex squared frequencies, and the actual phase-kernel residual; positive finite-box continuum modes are not called bound modes. Opposite-species laboratory frequencies are listed separately.\n')
    sr=[];op=[]
    for x in spec:
        slope=x['first_law']['dQ_dw'] if x['first_law'] else None
        for channel,y in x['channels'].items():
            if channel=='opposite':op.append([x['eta'],x['w'],x['N'],x['R'],str([float(z) for z in y['lowest_signed_modes'][:4]]),y['max_abs_Im_Omega']]);continue
            sr.append([x['eta'],x['w'],x['N'],x['R'],channel,slope,y['minimum_nonzero_Omega2'],len(y['negative_Omega2']),len(y['complex_Omega2']),y['phase_kernel_residual_max']])
    sections.append(table(['eta','w','N','R','channel','dQ/dw','lowest nonzero Omega2','negative count','complex count','phase residual'],sr))
    sections.append(table(['eta','w','N','R','opposite: four smallest |Omega|, signed','max |Im Omega|'],op))
    sections.append('Returned charged branch: the sign of dQ/dw alone does not classify these finite-grid gauged spectra. Compare the explicit slope with both negative and complex mode counts, and compare boxes before interpreting the lowest positive scattering mode:\n'+table(['eta','w','N','R','dQ/dw','negative modes','complex squared modes','lowest nonzero Omega2'],[(x['eta'],x['w'],x['N'],x['R'],x['dQ_dw'],x['negative_count'],x['complex_count'],x['lowest_nonzero_Omega2']) for x in summary['returned_branch_slope_comparison']]))
    sections.append('### Nonlinear PDE measurements\n'+table(['run','measured rate','finest linear rate','relative difference','max dE/E','max dQ+/Q+','fit RMS'],[(k,x['value'],x['finest_linear_reference'],x['relative_difference_to_finest'],x['max_relative_energy_drift'],x['max_relative_Qplus_drift'],x['fit_rms']) for k,x in pd.items()]))
    sections.append('Initial and final central measurements (full time series in data):\n'+table(['run','tau final','u0 initial','u0 final','|Phi+0| initial','|Phi+0| final'],[(k,data[k]['samples'][-1][0],data[k]['samples'][0][1],data[k]['samples'][-1][1],data[k]['samples'][0][2],data[k]['samples'][-1][2]) for k in pd]))
    sections.append('The 1e-3 unstable run enters a finite-amplitude regime: its fitted growth rate is not substituted for the linear eigenvalue. The 1e-4 control, refined grid, and reported fit window isolate the small-amplitude rate. Remaining differences include finite mesh, finite dt, nonlinear amplitude, finite fitting interval, and the numerical exterior boundary.\n')
    methods=Path(cfg['methods']);prefix=Path(cfg['methods_template']).read_text().split('<!-- BEGIN GENERATED RESULTS -->')[0];methods.write_text(prefix+'<!-- BEGIN GENERATED RESULTS -->\n'+'\n'.join(sections))
    # Compact scientific figure. No stylized/generated bitmap is involved.
    plt.rcParams.update({'font.size':10,'axes.grid':True,'grid.alpha':.2})
    fig,axs=plt.subplots(3,3,figsize=(17,14),constrained_layout=True)
    colors=['#2563a6','#d56825']
    for color,eta,label in zip(colors,[1,2],['primary','secondary']):
        n=sorted(rowsets['neutral_'+label],key=lambda x:x['wp']);axs[0,0].semilogy([x['wp'] for x in n],[x['Q_hat'] for x in n],'.-',color=color,label=f'eta={eta}')
        c=rowsets['charged_'+label];low=[x for x in c if 'arc' not in x['source']];high=[x for x in c if 'arc' in x['source']]
        low=sorted(low,key=lambda x:x['wp']);axs[0,1].semilogy([x['wp'] for x in low],[x['Q_hat'] for x in low],'.-',color=color,label=f'eta={eta}')
        axs[0,1].semilogy([x['wp'] for x in high],[x['Q_hat'] for x in high],'-',color=color)
    axs[0,0].set(title='Neutral localized families',xlabel='w',ylabel='Qhat');axs[0,0].legend()
    axs[0,1].set(title='Charged family folds (alpha=0.010)',xlabel='w+',ylabel='Qhat');axs[0,1].legend()
    at=[x for x in data['alpha_turn']['rows'] if not x['status'] and x['fp0']<2.5];axs[0,2].plot([x['fp0'] for x in at],[x['alpha'] for x in at],'.-')
    atmax=turns['primary_alpha_maximum']['state'];axs[0,2].plot(atmax['fp0'],atmax['alpha'],'o',color='#b51b35',label='refined maximum');axs[0,2].set(title='Coupling continuation at w+=0.75',xlabel='f+(0)',ylabel='alpha');axs[0,2].legend()
    for row,style,label in [(neutral,'--','neutral'),(charged,'-','charged')]:
        rr=np.array(row['r']);yy=np.array(row['y']);axs[1,0].plot(rr,yy[0],style,label='u '+label);axs[1,0].plot(rr,np.sqrt(yy[2]**2+yy[4]**2),style,label='f '+label)
    axs[1,0].set(xlim=(0,12),title='Independent scalar cavity at w=0.75',xlabel='r',ylabel='dimensionless field');axs[1,0].legend(fontsize=8)
    for kind,color in [('neutral',colors[0]),('charged',colors[1])]:
        entries=[x for x in spec if x['eta']==1 and x['kind']==kind and x['N']==256 and x['R']==70 and .85<=x['w']<=1 and 'arc' not in x['source']['source']];entries.sort(key=lambda x:x['w']);ch='symmetric' if kind=='neutral' else 'breathing'
        axs[1,1].plot([x['w'] for x in entries],[x['channels'][ch]['minimum_nonzero_Omega2'] for x in entries],'.-',color=color,label=kind)
    axs[1,1].axhline(0,color='black',lw=.8);axs[1,1].set(title='Lowest breathing squared frequency',xlabel='w',ylabel='Omega squared');axs[1,1].legend()
    mix=[0]+[x['f_EM'] for x in data['partial']['rows']]+[charged['f_EM']];axs[1,2].bar(['neutral','ratio .85','ratio .60','ratio .35','charged'],mix,color='#427f91');axs[1,2].set(title='Continuous charge-family samples',ylabel='electric energy / total energy');axs[1,2].tick_params(axis='x',rotation=25)
    for name,color,label in [('pde_neutral_refined',colors[0],'neutral'),('pde_charged_refined',colors[1],'charged')]:
        arr=np.array(data[name]['samples']);axs[2,0].plot(arr[:,0],(arr[:,1]-np.mean(arr[:,1]))*1000,color=color,label=label)
    axs[2,0].set(title='Nonlinear PDE: localized breathing',xlabel='substrate time tau',ylabel='1000 (u(0,t) - mean)');axs[2,0].legend()
    arr=np.array(data['pde_unstable_small']['samples']);axs[2,1].plot(arr[:,0],arr[:,1]-arr[0,1],label='nonlinear PDE')
    axs[2,1].set(title='Unstable neutral control, amplitude 1e-4',xlabel='substrate time tau',ylabel='u(0,t) - u(0,0)');axs[2,1].legend()
    for name,color,label in [('pde_neutral_refined',colors[0],'neutral'),('pde_charged_refined',colors[1],'charged'),('pde_unstable_small','#7b4791','unstable')]:
        arr=np.array(data[name]['samples']);axs[2,2].semilogy(arr[1:,0],np.maximum(abs(arr[1:,3]-arr[0,3])/arr[0,3],1e-17),color=color,label=label)
    axs[2,2].set(title='Conservative PDE energy drift',xlabel='substrate time tau',ylabel='absolute relative drift');axs[2,2].legend()
    fig.suptitle('Path B / Stage B1 — flat-space classical spherical results\nAuthor calculations; independent review pending',fontsize=17)
    Path(cfg['figure']).parent.mkdir(parents=True,exist_ok=True);fig.savefig(cfg['figure'],dpi=170);plt.close(fig)
    # Short report: exact repr for selected quoted values; table rounding is declared above.
    s=[]
    s.append('# Path B Stage B1 — author findings\n\nUncommitted against `'+cfg['base_commit']+'`; awaiting orchestrator audit and fresh independent Claude Opus review. The preregistration remains unread.\n')
    s.append('The literal parent supports connected nodeless neutral, charged, and partially charged spherical families in the tested flat-space preparations. At eta=1, alpha=0.010, w=0.75, the neutral state has Qhat='+repr(neutral['Q_hat'])+' and Ehat='+repr(neutral['E_hat'])+'; the charged state has Qhat='+repr(charged['Q_hat'])+', Ehat='+repr(charged['E_hat'])+', and electric energy fraction '+repr(charged['f_EM'])+'. These are dimensionless classical values, not assigned physical masses or elementary charge counts.\n')
    s.append('The charged frequency minima are '+repr(turns['primary_frequency_minimum']['state']['wp'])+' (eta=1) and '+repr(turns['secondary_frequency_minimum']['state']['wp'])+' (eta=2). Arclength continuation passes the turns. At eta=1 and w+=0.75, the connected family has a coupling maximum alpha='+repr(atmax['alpha'])+'; this is not a global nonexistence proof. The three intermediate electric fractions are '+', '.join(repr(x['f_EM']) for x in data['partial']['rows'])+'.\n')
    s.append('Direct action variation verifies both local Noether identities, the metric stress tensor, on-shell stress conservation, the Derrick/von Laue relation, and the Legendre/Gauss identity. The reported electric energy retains both box and analytic exterior terms. Collocation is checked against sparse finite-difference Newton and multiple grids/boxes; exact phase modes, both neutral channels, charged breathing, and the opposite-charge cavity spectrum are included. The raw spectra and branch-slope comparisons distinguish stable samples from unstable samples without assuming a slope theorem.\n')
    s.append('The neutral high-frequency breathing mode becomes unstable. The returned charged samples have positive dQ/dw without a resolved spherical growing mode on the tested grids/boxes; the charge slope alone therefore does not classify these gauged samples. Localized stress closure is an input for an autonomous defect model, but does not derive Newtonian free fall.\n')
    s.append('Refined nonlinear PDE runs measure neutral and charged breathing rates '+repr(pd['pde_neutral_refined']['value'])+' and '+repr(pd['pde_charged_refined']['value'])+'. Their maximum relative energy drifts are '+repr(pd['pde_neutral_refined']['max_relative_energy_drift'])+' and '+repr(pd['pde_charged_refined']['max_relative_energy_drift'])+'. The small-amplitude unstable control measures growth '+repr(pd['pde_unstable_small']['value'])+' against the finest linear rate '+repr(pd['pde_unstable_small']['finest_linear_reference'])+'. Full charge drift and fit/convergence errors are in the methods tables.\n')
    s.append('Normalization matters: Q_s=beta*Qhat_s, beta=chi_0^2/(hbar*c*m_Phi^2). The Coulomb-tail formula uses Qhat; Q_em=q_e(Q_+-Q_-) and the physical first law use Q_s. No beta value is assumed.\n')
    s.append('Read [methods](path_b_stage1_b1_methods.md), [manifest](../../../research/pde_ledger_v3/_measurements/path_b_stage1_b1.json), and [figure](figures/path_b_stage1_b1.png). The manifest indexes exact sources, raw profiles/spectra/time series, every run and failed trial, memory records, and preservation checks. Locked Papers 1–4 and the excluded research sectors were not modified.\n')
    s.append('Open for audit: finite-grid and numerical-exterior errors, marginal modes near turns, and the interpretation of the connected-family bounds. Stability here is spherical and classical. No independent review verdict, nonspherical stability claim, gravity derivation, or Stage B2/B3 result is asserted.\n')
    Path(cfg['report']).write_text('\n'.join(s))
    out={'summary_file':str(ar.output),'figure':cfg['figure'],'methods':cfg['methods'],'report':cfg['report'],'kernel_hwm_bytes':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024}
    print(json.dumps({'package_completion':out}),flush=True)
if __name__=='__main__':main()
