#!/usr/bin/env python3
"""Eight vector figures from immutable saved JSON; no historical producers."""
from common import *
import datetime
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
def main():
 root,out=cli();guarded();out.mkdir(parents=True,exist_ok=True)
 plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.titlesize':10,'axes.labelsize':9,'legend.fontsize':8,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False,'axes.grid':True,'grid.alpha':.18,'savefig.bbox':'tight'})
 paths=[MEAS+'path_b_stage1_b1_data/package_summary.json.gz',MEAS+'path_b_stage2_b2_data/analysis.json.gz',MEAS+'path_b_stage3_b3_data/raw/analysis_completion.json.gz',MEAS+'path_b_stage3_b3_data/raw/work_diagnostics.json.gz',MEAS+'path_b_stage3_b3_data/raw/field_forces.json.gz']
 one,two,three,work,forces=[read(root/p) for p in paths];manifest=[]
 colors={'neutral':'#2166ac','charged':'#b35806','high_em':'#6a3d9a','partial':'#1b7837','secondary_neutral':'#67a9cf','secondary_charged':'#f1a340'}
 def finish(fig,name,source_ids,pointers,caption):
  fig.tight_layout(pad=1.4);file=out/(name+'.pdf');fig.savefig(file,metadata={'Creator':'Paper 5 saved-data renderer','CreationDate':datetime.datetime.fromtimestamp(int(EPOCH),datetime.timezone.utc),'ModDate':datetime.datetime.fromtimestamp(int(EPOCH),datetime.timezone.utc)});plt.close(fig)
  manifest.append({'name':name,'sha256':sha(file),'caption':caption,'sources':[{'path':paths[i],'sha256':sha(root/paths[i]),'pointer':p} for i,p in zip(source_ids,pointers)]})
 fig,ax=plt.subplots(1,3,figsize=(10.7,3.2))
 fold=one['turns']['primary_frequency_minimum']['state']['fp0']
 groups=[('neutral',one['branches']['neutral_primary'],colors['neutral'],'o'),('charged primary',[r for r in one['branches']['charged_primary'] if r['fp0']<=fold],colors['charged'],'o'),('charged returned',[r for r in one['branches']['charged_primary'] if r['fp0']>fold],'#6a3d9a','x')]
 for label,rows,color,marker in groups:
  ax[0].scatter([r['Q_hat'] for r in rows],[r['E_over_Q_hat'] for r in rows],s=13,label=label,color=color,marker=marker);ax[1].scatter([r['wp'] for r in rows],[r['R_wall'] for r in rows],s=13,color=color,marker=marker);ax[2].scatter([r['wp'] for r in rows],[100*r['f_EM'] for r in rows],s=13,color=color,marker=marker)
 ax[0].set(xscale='log',xlabel=r'$\widehat Q$',ylabel=r'$\widehat E/\widehat Q$',title='A  Binding along saved branches');ax[0].axhline(1,color='0.4',lw=.8,ls=':');ax[0].legend();ax[1].set(xlabel=r'$w_+$',ylabel=r'$R_{\rm wall}$',title='B  Radius variation');ax[2].set(xlabel=r'$w_+$',ylabel='EM energy fraction (%)',title='C  Charged frequency fold')
 finish(fig,'01_bound_families',[0,0],['/branches','/turns/primary_frequency_minimum/state/fp0'],'Saved continuations; charged rows are split at the saved fold fp0, with distinct returned markers. The unity line marks the free-wave threshold.')
 fig,ax=plt.subplots(1,3,figsize=(10.7,3.1))
 c=one['branches']['charged_primary'];ax[0].semilogy([r['wp'] for r in c],[max(abs(r['virial_relative']),1e-16) for r in c],'.',label='tail completed');ax[0].semilogy([r['wp'] for r in c],[abs(r['virial_without_tail']/r['E_hat']) for r in c],'.',label='box only');ax[0].set(xlabel=r'$w_+$',ylabel='Relative stress residual',title='A  Exterior stress matters');ax[0].legend()
 for row in two['boost']:
  vals=row['ratios'];ax[1].plot([v['v'] for v in vals],[(v['P_over_gamma_v_Erest']-1)*1e11 for v in vals],'.-',color=colors[row['state']],label=row['state'].replace('_',' '))
 ax[1].set(xlabel=r'$v/c$',ylabel=r'$10^{11}[P/(\gamma vE_0)-1]$',title='B  Total translational inertia');ax[1].legend(fontsize=6)
 for row in two['gravity_limits']:ax[2].scatter([row['state'].replace('secondary_',r'$\eta=2$'+'\n').replace('_','\n')],[row['max_Komar_ratio_error']*1e12],color=colors[row['state']])
 ax[2].set(ylabel=r'$10^{12}\max|M_K/M_{ADM}-1|$',title='C  Covariant stationary identity');ax[2].tick_params(axis='x',labelsize=7)
 finish(fig,'02_stress_inertia',[0,1,1],['/branches/charged_primary','/boost','/gravity_limits'],'Exact-tail stress closure, boosted momentum and the Komar/ADM consistency identity; the latter is not an independent boost at nonzero gravity.')
 fig,ax=plt.subplots(1,2,figsize=(9.7,3.5));r3=two['round3']
 for target,state in [('charged_minus_neutral','charged'),('high_em_minus_neutral','high_em')]:
  for bc,style in [('flat','--'),('curved_exact','-')]:
   rows=[v for v in r3['slopes'] if v['target']==target and v['metric']=='gr' and v['bc']==bc and v['R']==96 and v['h']==.3]
   if rows:
    row=rows[0];ax[0].plot(np.array(row['g'])*1e4,np.array(row['y'])*1e6,style,marker='o' if state=='charged' else 's',mfc='none' if bc=='flat' else colors[state],color=colors[state],label=state.replace('_',' ')+' / '+bc.replace('_exact',''))
  for j,route in enumerate(['direct','analytic']):
   summary=r3['summaries'][target]['curved_exact'][route];y=(0 if state=='charged' else 1)+.15*(j-.5);center=summary['primary']['intercept']*1e6;lo,hi=np.array(summary['expanded_sensitivity_range'])*1e6
   ax[1].errorbar(center,y,xerr=[[center-lo],[hi-center]],fmt='o' if j==0 else 's',color=colors[state],mfc=colors[state] if j==0 else 'white',capsize=3)
 ax[0].set(xlabel=r'$10^4g$',ylabel=r'$10^6(a_s-a_n)/(-g)$',title='A  Boundary dependence: R=96, h=0.3');ax[0].legend(fontsize=7,loc='center right',bbox_to_anchor=(.99,.34))
 ax[1].axvline(0,color='0.4',ls=':',lw=.9);ax[1].set(yticks=[0,1],yticklabels=['charged','high EM'],xlabel='Triple-limit difference (ppm)',title='B  Full sensitivity envelopes');ax[1].text(.03,.45,'filled: numerical g limit\nopen: analytic boundary subtraction',transform=ax[1].transAxes,fontsize=8)
 finish(fig,'03_free_fall',[1,1],['/round3/slopes','/round3/summaries'],'Separate flat and curved initial Gauss boundary data. Central continuum/infinite-domain/zero-gradient estimates are ppm-scale; deterministic sensitivity envelopes are much wider.')
 fig,ax=plt.subplots(1,2,figsize=(9.7,3.4))
 for row in three['nonspherical_stability']:
  if row['ell']==2 and row['L']==24:
   ax[0].plot(row['t'],row['quadrupole_delta_normalized'],ls='-' if row['h']==.4 else '--',color=colors[row['state']],label=row['state'].replace('_',' ')+f", h={row['h']}")
  if row['ell']==1 and row['h']==.4:
   ax[1].plot(row['t'],np.array(row['charge_center'])[:,2],color=colors[row['state']],label=row['state'].replace('_',' '))
 ax[0].set(xlabel=r'$\tau$',ylabel='Saved normalized quadrupole difference',title='A  Quadrupole: finite-time persistence');ax[0].legend(fontsize=7,ncol=2);ax[1].set(xlabel=r'$\tau$',ylabel='Charge-number centre, z',title='B  Dipolar perturbations');ax[1].legend()
 finish(fig,'04_nonspherical',[2],['/nonspherical_stability'],'Three-dimensional dipolar and quadrupolar preparations. The interval does not establish long-time boundedness, a full oscillation or asymptotic stability.')
 fig,ax=plt.subplots(1,2,figsize=(9.7,3.5))
 for sign,style in [(1,'o'),(-1,'s')]:
  for centroid,color in [('total_partition_CoE','#2166ac'),('charge_center','#b35806')]:
   cases=[r for r in three['two_body_Coulomb'] if r['state']=='charged' and r['charge_sign']==sign and r['lattice']['h']==.2 and r['lattice']['R']==36 and 'phase' not in r['name']];cases.sort(key=lambda r:r['separation'])
   vals=[next(f for f in r['fits'] if f['centroid']==centroid and f['window']==[0.,8.])['ratio_to_Coulomb'] for r in cases]
   ax[0].plot([r['separation'] for r in cases],vals,marker=style,color=color,ls='-' if sign==1 else '--',label=('total energy' if centroid.startswith('total') else 'charge centre')+(' / like' if sign==1 else ' / opposite'))
   row=next(r for r in cases if r['separation']==28);fits=[f for f in row['fits'] if f['centroid']==centroid]
   ax[1].plot([sum(f['window'])/2+(-.045 if sign==1 else .045) for f in fits],[f['ratio_to_Coulomb'] for f in fits],style,color=color,mfc=color if sign==1 else 'white',ms=5 if sign==1 else 6,label=('total energy' if centroid.startswith('total') else 'charge centre')+(' / like' if sign==1 else ' / opposite'))
 for a in ax:a.axhline(1,color='0.4',ls=':',lw=.9)
 ax[0].set(xlabel='Separation d',ylabel='Acceleration / point Coulomb',title='A  Observable-dependent approach');ax[0].legend(fontsize=7);ax[1].set(xlabel='Fit-window midpoint (markers offset)',ylabel='Acceleration / point Coulomb',title='B  Window sensitivity at d=28');ax[1].legend(fontsize=7,loc='center right',bbox_to_anchor=(.99,.30))
 finish(fig,'05_coulomb',[2],['/two_body_Coulomb'],'Both energy-partition and charge-centre observables are shown. At d=28 the former is stable across windows; the charge-centre departure is strongly window dependent.')
 fig,ax=plt.subplots(1,3,figsize=(10.7,3.4))
 for sign,mark in [(1,'o'),(-1,'s')]:
  cases=[r for r in three['magnetic_interaction'] if r['state']=='charged' and r['h']==.4 and r['L']==30 and r['orientation']==sign and r['v']>0]
  for r in cases:
   f=next(f for f in r['fits'] if f['centroid']=='charge_center' and f['window']==[0.,10.]);ax[0].scatter(r['v']**2,f['shift']*1e5,marker=mark,color='#7b3294' if sign==1 else '#008837')
 ax[0].set(xlabel=r'$v^2$',ylabel=r'$10^5\Delta a_\perp$',title='A  Magnetic shift: charge centre');ax[0].text(.03,.04,'circles: parallel\nsquares: antiparallel',transform=ax[0].transAxes,fontsize=8)
 for state in ['neutral','charged']:
  xs=[];ys=[]
  for h in [.4,.6]:
   plus=next(r for r in three['gravitomagnetism'] if r['state']==state and r['h']==h and r['v']==.1 and r['Bg']==.001);minus=next(r for r in three['gravitomagnetism'] if r['state']==state and r['h']==h and r['v']==.1 and r['Bg']==-.001)
   a=next(f['fit']['acceleration'] for f in plus['fits'] if f['centroid']=='CoE' and f['window'][0]==0 and abs(f['window'][1]-12)<1e-12);b=next(f['fit']['acceleration'] for f in minus['fits'] if f['centroid']=='CoE' and f['window'][0]==0 and abs(f['window'][1]-12)<1e-12);xs.append(h*h);ys.append((a-b)/(.0002));
  ax[1].plot(xs,ys,'o-',color=colors[state],label=state)
  r=next(r for r in work['TT'] if r['name']==f'3d_tt_{state}_h0p4_e0p0002_w0p4');ax[2].semilogy([0,1],[r['max_abs_raw_work_residual_over_work'],r['matched_flat']['max_abs_subtracted_work_residual_over_work']],'o-',label=state,color=colors[state])
 ax[1].set(xlabel=r'$h^2$',ylabel=r'$a_{\rm odd}/(vB_g)$',title='B  Uniform-curl shift covariance');ax[1].legend();ax[2].set(xticks=[0,1],xticklabels=['raw','matched flat'],ylabel='Max residual / work amplitude',title='C  TT work resolution')
 finish(fig,'06_magnetic_tensor',[2,2,3],['/magnetic_interaction','/gravitomagnetism','/TT'],'Magnetic velocity shifts, uniform-curl shift response, and raw versus matched-flat TT work. Two grid levels support an h-squared interpretation but do not measure a convergence order.')
 fig,ax=plt.subplots(1,2,figsize=(9.7,3.5))
 for row in three['self_binding']:
  v=row['rows'];ax[0].plot([r['kappa'] for r in v],[r['ADM_over_Eflat'] for r in v],'.-',color=colors[row['state']],label=row['state'].replace('_',' '));ax[1].plot([r['kappa'] for r in v],[r['center_lapse'] for r in v],'.-',color=colors[row['state']])
 ax[0].set(xlabel=r'$\kappa_{\rm grav}$',ylabel=r'$M_{ADM}/E_{flat}$',title='A  Fixed-charge self-binding');ax[0].legend(fontsize=7);ax[1].set(xlabel=r'$\kappa_{\rm grav}$',ylabel=r'$N(0)$',title='B  Central lapse along continuation')
 finish(fig,'07_self_gravity',[2],['/self_binding'],'Saved successful fixed-charge continuations. Endpoints are limited by either memory or nonlinear solver behavior and do not prove a physical turning point.')
 fig,ax=plt.subplots(1,3,figsize=(10.7,3.4))
 for order,style in [(2,'o--'),(3,'s-')]:
  fit=[r for r in three['deflection_fits'] if r['outer_over_b']==1000 and r['tol']==2e-12 and r['order']==order];fit.sort(key=lambda r:r['min_b_over_wall']);ax[0].plot([r['min_b_over_wall'] for r in fit],[r['coefficients'][0] for r in fit],style,label=f'fit order {order}')
  fit=[r for r in three['orbital_precession_fits'] if r['eccentricity']==.3 and r['order']==order];fit.sort(key=lambda r:r['min_p_over_wall']);ax[1].plot([r['min_p_over_wall'] for r in fit],[r['coefficients'][2] for r in fit],style)
  fit=[r for r in three['Shapiro_fits'] if r['min_b_over_wall']==20 and r['order']==order];fit.sort(key=lambda r:r['outer_over_flat_b']);ax[2].plot([r['outer_over_flat_b'] for r in fit],[r['coefficients'][0] for r in fit],style)
 ss=np.linspace(16,64,180);zz=np.sqrt(ss*ss-1);ax[2].plot(ss,4*np.arcsinh(zz)-2*zz/ss,':',color='black',label='exact Eq. (16)');ax[2].legend(fontsize=7)
 ax[0].set(xlabel=r'Minimum $b/R_{wall}$',ylabel='Fitted coefficient of m/b',title='A  Exterior null deflection');ax[0].legend();ax[1].set(xlabel=r'Minimum $p/R_{wall}$',ylabel=r'Fitted coefficient of $m^2/p^2$',title='B  Orbital truncation sensitivity');ax[2].set(xlabel=r'$S=R/b_0$',ylabel='Leading fixed-endpoint delay coefficient',title='C  Fixed-endpoint delay sensitivity')
 finish(fig,'08_optics_orbits',[2,2,2],['/deflection_fits','/orbital_precession_fits','/Shapiro_fits'],'Free fits from saved trajectories. Only the leading fixed-endpoint delay coefficient is treated as a resolved measurement; higher coefficients are excluded.')
 manifest[-1]['analytic_overlay']={'formula':'4 asinh(sqrt(S^2-1))-2 sqrt(S^2-1)/S','equation':'eq:Shapiro','domain':[16,64],'role':'Analytic comparison; not an added numerical trajectory.'}
 write(out/'FIGURE_MANIFEST.json',{'baseline':BASE,'renderer_sha256':sha(Path(__file__)),'figures':manifest,'data_policy':'Saved JSON measurements plus the explicitly labeled exact Eq. (16) overlay; no B1/B2/B3 producer imports.'})
if __name__=='__main__':main()
