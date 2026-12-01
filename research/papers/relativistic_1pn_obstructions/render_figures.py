#!/usr/bin/env python3
"""Vector figures from immutable saved records; no historical producer is imported."""
import argparse,json,hashlib
from fractions import Fraction
from pathlib import Path
import os
os.environ.setdefault('MPLCONFIGDIR',str(Path(__file__).resolve().parent/'_scratch'/'mpl'))
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

def main():
 p=argparse.ArgumentParser();p.add_argument('--input',required=True);p.add_argument('--output',required=True);a=p.parse_args();root=Path(a.input);out=Path(a.output);out.mkdir(parents=True,exist_ok=True);used={};figs=[]
 plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.titlesize':10,'axes.labelsize':9,'legend.fontsize':8,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False,'savefig.bbox':'tight','figure.constrained_layout.use':True})
 colors=['#185b78','#c25b32','#5f7f45','#765685']
 def data(name):
  path=root/'evidence/research/pde_ledger_v3/_measurements'/(name+'.json');used[str(path.relative_to(root))]=hashlib.sha256(path.read_bytes()).hexdigest();return json.loads(path.read_text())
 paired_path=root/'calculations/results/verification_summary.json'
 used[str(paired_path.relative_to(root))]=hashlib.sha256(paired_path.read_bytes()).hexdigest()
 paired={r['id']:r['sympy'] for r in json.loads(paired_path.read_text())['checks']}
 number=lambda key:float(Fraction(paired[key].replace(' ','')))
 ledger_path=root/'PARAMETER_LEDGER.json';used[str(ledger_path.relative_to(root))]=hashlib.sha256(ledger_path.read_bytes()).hexdigest()
 def save(fig,name,scope):
  path=out/(name+'.pdf');fig.savefig(path,metadata={'CreationDate':None,'ModDate':None,'Creator':'Paper 3 saved-data renderer'});plt.close(fig);figs.append({'file':str(path.relative_to(root)),'sha256':hashlib.sha256(path.read_bytes()).hexdigest(),'scope':scope})
 # Solid arrows mean derivation under the named premise; dashed arrows are identifications/obligations.
 fig,ax=plt.subplots(figsize=(7.1,4.35));ax.set(xlim=(0,10),ylim=(0,10));ax.axis('off')
 def box(x,y,w,h,text,color):
  ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0.10',facecolor=color,edgecolor='#6b7880',linewidth=.7));ax.text(x+w/2,y+h/2,text,ha='center',va='center',fontsize=8.5)
 def arrow(p,q,dash=False):ax.annotate('',xy=q,xytext=p,arrowprops=dict(arrowstyle='->',lw=1.3,color='#33444b',linestyle='--' if dash else '-'))
 box(.1,7.1,2.9,2,'PAPER 1: stipulated\ncarrier + mobile defect\nopening / support laws','#e7f0f4');box(3.55,7.1,2.9,2,'PAPER 2: stipulated\nangular / compact laws\nbulk loading + interface','#e7f0f4');box(7,7.1,2.9,2,'PAPER 3: stipulated\nscalar / tensor actions\nmatter + clock laws','#e7f0f4')
 box(.1,4.1,2.9,1.8,'Conditional 0PN inertia\nand gliding free fall\nclosed-stress accounting','#edf2e7');box(3.55,4.1,2.9,1.8,'Maxwell map; conditional\ncharge + guided light\nattachment / layer exclusions','#edf2e7');box(7,4.1,2.9,1.8,'S1/S2/T1 exclusions\nFP + EH reference only\nweak residual scalar','#edf2e7')
 for x in [1.55,5,8.45]:arrow((x,7.05),(x,5.98))
 box(2.2,1.1,5.6,1.7,'PAPER 4: one fixed local parent action\nconstraints + universal stress + common cones\nvacuum decoupling + radiative Lorentz protection','#f5ebdf')
 for x,target in zip([1.55,5,8.45],[3,5,7]):arrow((x,4.02),(target,2.89),True)
 ax.text(5,.45,'Solid: consequence within a declared model     Dashed: identification still to derive',ha='center',fontsize=8)
 ax.text(5,9.65,'Model dependencies and constitutive ledger',ha='center',weight='bold',fontsize=12)
 save(fig,'trilogy_ledger','Diagram of stipulated inputs, conditional consequences and unclosed fixed-action handoff; not a derivation across dashed links.')
 d=data('unified_1pn_stage1_summary');strength=data('unified_1pn_stage1_strength_summary');alg=data('unified_1pn_stage1_algebra')
 fig,axs=plt.subplots(1,2,figsize=(7.1,3.1));ix=[0,4,6,8,10,11];labels=['S1',r'S2: $\kappa_{\rm sub}=0$',r'S2: $\kappa_{\rm sub}=1$',r'S2: $\kappa_{\rm sub}=2$','EH',r'linear $\beta_{\rm PPN}=0$'];vals=[d['rows'][i]['ratio'] for i in ix]
 axs[0].bar(range(len(ix)),vals,color=[colors[1]]+[colors[2]]*3+[colors[0],colors[3]]);axs[0].axhline(number('ppn.eh'),color='gray',ls='--',lw=1);axs[0].set_xticks(range(6),labels,rotation=35,ha='right');axs[0].set_ylabel('Perihelion / GR');axs[0].set_title(r'(a) Computed orbits: $\nu=4/25,\ \chi=1$')
 for i,(name,record_id,col) in enumerate([('S1','s1.ratio',colors[1]),('EH','ppn.eh',colors[0]),('linear','ppn.linear',colors[3])]):
  limit=number(record_id)
  r=strength['rows'][i];axs[1].loglog([1/r['a_primary'],1/r['a_weak']],[abs(r['ratio_primary']-limit),abs(r['ratio_weak']-limit)],'o-',label=name,color=col)
 axs[1].set(xlabel='Inverse semimajor axis (solver units)',ylabel='Absolute offset from leading ratio',title='(b) Truncation-strength controls');axs[1].legend();save(fig,'orbits','Saved Hamiltonian-truncated orbits and strength controls; residuals are not physical 2PN predictions.')
 alpha=alg['rows'][8]['alpha_H'];b1=alg['rows'][8]['beta1'];b2=alg['rows'][8]['beta2'];cp=alg['rows'][8]['c1'];pp=alg['rows'][8]['p'];u=np.linspace(0,.07,300)
 fig,axs=plt.subplots(1,3,figsize=(7.1,2.9));xx=np.arange(3);unmatched=[number('clock.unmatched'+str(i)) for i in range(3)];coscaled=[number('clock.coscaled'+str(i)) for i in range(3)];axs[0].bar(xx-.16,unmatched,.32,label='Unmatched',color=colors[1]);axs[0].bar(xx+.16,coscaled,.32,label='Co-scaled',color=colors[0]);axs[0].set_xticks(xx,['Atomic','Cavity','Throat'],rotation=25);axs[0].set(ylabel='Clock slope in Φ / c²',title='(a) Same leading rays',ylim=(0,3.1));axs[0].legend(loc='upper left',fontsize=7)
 for j,value in enumerate(unmatched):
  if value==0:
   axs[0].plot(xx[j]-.16,value,marker='_',markersize=10,markeredgewidth=2,color=colors[1],clip_on=False,zorder=5)
   axs[0].annotate('0',(xx[j]-.16,value),xytext=(0,5),textcoords='offset points',ha='center',va='bottom',fontsize=8,color=colors[1])
 axs[1].plot(u,1-b1*u,label='Linear',color=colors[1]);axs[1].plot(u,(1+cp*u)**(-pp),label='Added nonlinear law',color=colors[0]);axs[1].set(xlabel='u = −Φ / c²',ylabel='Normalized thickness',title='(b) Constitutive alternatives');axs[1].legend(fontsize=7)
 for name,h,col in [('Linear',1-b1*u,colors[1]),('Global',(1+cp*u)**(-pp),colors[0])]:axs[2].plot(u,np.sqrt(1-2*alpha+2*alpha/h),label=name,color=col)
 axs[2].plot(u,1+2*u+7*u*u/4,'--',color='black',label='GR through u²');axs[2].set(xlabel='u',ylabel='Optical index',title='(c) Matched Taylor order');axs[2].legend(fontsize=7);save(fig,'clocks_optics','Algebraic constitutive illustrations, not new ray simulations. Global curve matched only through quadratic order.')
 bounds=data('unified_1pn_stage1_bounds');c=bounds['rows'][2];ew=bounds['rows'][3]
 fig,axs=plt.subplots(1,2,figsize=(7.1,3.6));axs[0].loglog(c['ell_m'],c['T3a_MICROSCOPE_f_upper'],label='T3a: MICROSCOPE template',color=colors[1]);axs[0].loglog(c['ell_m'],c['T3a_T3b_Cassini_template_f_upper'],label='T3a / T3b: Cassini template',color=colors[0]);axs[0].set(xlabel='Scalar range (m)',ylabel='Upper scalar fraction',ylim=(1e-13,1.3),title='(a) Separate observables');axs[0].legend(fontsize=7,loc='upper center',bbox_to_anchor=(.5,-.25));axs[0].text(.98,.47,'T3b: no\nmissing-binding\nMICROSCOPE curve',transform=axs[0].transAxes,fontsize=7,ha='right',bbox=dict(facecolor='white',edgecolor='none',alpha=.95))
 axs[1].loglog(np.array(ew['ell_m'])*1e6,ew['alpha_95_plot'],color=colors[2]);axs[1].axhline(1,ls='--',color='gray',lw=1);axs[1].set(xlabel='Scalar range (μm)',ylabel='Yukawa strength |αY|',title='(b) Eöt-Wash published boundary');save(fig,'scalar_bounds','Frozen independent one-observable curves. No joined likelihood. Eot-Wash shown only over digitized domain.')
 wave=data('unified_1pn_stage1_quadrupole');continuum=data('unified_1pn_stage2_derivations');rads=continuum['rows'][13]['radial_values'];leak=continuum['rows'][14];ws=wave['rows'][112]
 fig,axs=plt.subplots(2,2,figsize=(7.1,4.55));vals=[v for v in rads if v['measured_over_continuum'] is not None];rr=np.array([v['r'] for v in vals]);amp=np.array([v['polar_amplitude'] for v in vals]);live=amp*np.array([v['measured_over_continuum'] for v in vals]);axs[0,0].plot(rr,amp*1e7,'o-',label='Continuum',color=colors[0]);axs[0,0].plot(rr,live*1e7,'x--',label='Computed 95³ grid',color=colors[1]);axs[0,0].set(xlabel='Radius',ylabel='Polar amplitude × 10⁷',title='(a) Near-zone TT comparator');axs[0,0].legend()
 xx=np.arange(2);axs[0,1].bar(xx-.24,leak['point_channel_ratios'][1:],.24,label='Point limit',color=colors[2]);axs[0,1].bar(xx,leak['finite_channel_ratios'][1:],.24,label='Gaussian analytic',color=colors[0]);axs[0,1].bar(xx+.24,[ws['T1_vector_power_over_TT'],ws['T1_scalar_power_over_TT']],.24,label='Numerical',color=colors[1]);axs[0,1].set_xticks(xx,['Vector','Scalar']);axs[0,1].set(ylabel='Unwanted power / TT',title='(b) T1 radiative channels');axs[0,1].legend(fontsize=7)
 pre=continuum['rows'][15:18];axs[1,0].plot(rr,[100*r['fraction_of_fitted_amplitude'] for r in pre],'o-',label='Before center arrival',color=colors[1]);axs[1,0].plot(rr,[100*r['before_center_minus_3sigma_fraction'] for r in pre],'s-',label='Before r − 3σ',color=colors[0]);axs[1,0].set(xlabel=r'Radius ($c_{\rm gw}=1$)',ylabel='Plus peak / fitted amplitude (%)',title='(c) Finite source versus precursor');axs[1,0].legend(fontsize=7)
 axs[1,1].scatter([0,1,2],[ws['TT_work_over_quad'],ws['TT_detector_over_quad'],continuum['rows'][13]['continuum_angular_power_over_quad']],color=[colors[2],colors[1],colors[0]],s=45,zorder=3);axs[1,1].set_xticks([0,1,2],['Numerical\nwork','Numerical\ndetector','Continuum\ndetector']);axs[1,1].set_xlim(-.5,2.5);axs[1,1].axhline(1,color='black',ls='--',lw=1);axs[1,1].set(ylim=(.97,1.04),ylabel='Power / far-zone quadrupole',title='(d) Distinct power estimators');save(fig,'quadrupole','Computed 95-cubed quadrupole run compared to pinned continuum values and source-width factors; no PDE replay or convergence claim.')
 binaries=data('unified_1pn_stage2_corridor2_pf_and_binary');fig,axs=plt.subplots(2,2,figsize=(7.1,5.3))
 for j,ix in enumerate([9,66]):
  b=binaries['rows'][ix];n=np.array(b['n']);m=np.array(b['monopole_power_unit_coeff_W'])/b['P_GR_W'];d=np.array(b['dipole_power_unit_coeff_W'])/b['P_GR_W'];q=np.array(b['scalar_quadrupole_unit_coeff_W'])/b['P_GR_W'];
  axs[0,j].semilogy(n[:25],m[:25],'o-',label=r'Monopole / $(f_{\rm sc}b_{\rm mon}^2)$',ms=3,color=colors[1]);axs[0,j].semilogy(n[:25],d[:25],'s-',label=r'Dipole / $(f_{\rm sc}\delta_{\rm charge}^2)$',ms=3,color=colors[0]);axs[0,j].set(xlabel=r'Harmonic $n_{\rm h}$',ylabel=r'$P_{n_{\rm h}}/P_{\rm GR}$',title=b['name'],ylim=(1e-25,1e5));axs[0,j].legend(fontsize=7)
  massgrid=np.linspace(0,20,401)
  for coeff,exponent,label,col in [(m,.5,'Monopole',colors[1]),(d,1.5,'Dipole',colors[0]),(q,2.5,'Universal quadrupole',colors[2])]:
   yy=np.array([np.sum(coeff*np.maximum(0,1-(x/n)**2)**exponent)/np.sum(coeff) for x in massgrid]);axs[1,j].semilogy(massgrid,np.maximum(yy,1e-18),label=label,color=col)
  axs[1,j].set(xlabel='Mass frequency / Ω',ylabel='Power / massless power',ylim=(1e-16,1.5));axs[1,j].legend(fontsize=7)
 save(fig,'binary_harmonics','Reweighted saved harmonics at fixed charges/orbits. Universal quadrupole separate; no static Yukawa double suppression and no strong-field inference.')
 (out/'FIGURE_MANIFEST.json').write_text(json.dumps({'inputs':used,'figures':figs,'renderer_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'policy':'No raster data or historical simulation replay; analytic plotting is labeled.'},indent=2)+'\n');print(json.dumps({'vector_figures':len(figs)}))
if __name__=='__main__':main()
