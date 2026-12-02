#!/usr/bin/env python3
"""Vector plots from pinned JSON only. Curves evaluate saved formulas, not old producers."""
from common import *
import os
os.environ.setdefault('MPLCONFIGDIR',str(ROOT/'_scratch/mpl'))
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import sympy as sp
from scipy.special import sici
from datetime import datetime,timezone
C=['#176B89','#D86C3A','#5A8D54','#8D659B']
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.titlesize':10,'axes.labelsize':9,'legend.fontsize':8,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'axes.prop_cycle':plt.cycler(color=C),'savefig.facecolor':'white'})

def main():
 root,out=cli();guarded();out.mkdir(parents=True,exist_ok=True);sources=[];records=[]
 def get(stem,ptr):
  path=MEAS+'paper4_stage1'+stem+'.json';sources.append({'path':path,'pointer':ptr,'sha256':sha(root/path)});return pointer(read(root/path),ptr)
 def save(fig,name,note):
  fig.savefig(out/(name+'.pdf'),metadata={'Title':name.replace('_',' '),'Author':'Paper 4','CreationDate':datetime(2026,12,2,tzinfo=timezone.utc),'ModDate':datetime(2026,12,2,tzinfo=timezone.utc)})
  records.append({'name':name,'sha256':sha(out/(name+'.pdf')),'sources':list(sources),'scope':note});sources.clear();plt.close(fig)
 def panels(n,size):return plt.subplots(1,n,figsize=size,layout='constrained')
 # Editorial qualitative synopsis: record supporting source pointers without pretending to transform their numeric values.
 for stem,ptr in [('a_a1','/omega_squared_roots'),('a_a2','/modes'),('b_dispersive_metric','/numerical'),('c_tensor','/helicity'),('d_classical_v2','/characteristics')]:
  path=MEAS+'paper4_stage1'+stem+'.json';pointer(read(root/path),ptr);sources.append({'path':path,'pointer':ptr,'sha256':sha(root/path)})
 fig,ax=panels(2,(7.2,3.5))
 items=[('A','Embedding scalar; displacement\nand microrotation fields','No tensor helicities;\nisotropic exterior cancellation'),('B','Auxiliary metric with\nspatially dispersive loops','PV-mass dependence;\nbroken gauge kernel'),('C','Scalar-charge tensor /\nspatial-diffeomorphism ADM','Wrong source conservation /\nunprotected preferred frame'),('D','Phonon, scalar matter,\ntransverse curl light','No resting-matter drain;\ncutoff-dependent probe speeds')]
 for a in ax:a.set_xlim(0,1);a.set_ylim(0,4);a.axis('off')
 ax[0].set_title('Linear field content',loc='left',fontweight='bold');ax[1].set_title('Decisive obstruction',loc='left',fontweight='bold')
 for i,(cl,left,right) in enumerate(items):
  y=3.55-i
  for a in ax:a.axhline(y-.48,color='#DDE3E8',lw=.7)
  ax[0].text(.01,y,cl,color=C[i],fontsize=17,fontweight='bold',va='center');ax[0].text(.15,y,left,va='center');ax[1].text(.01,y,right,va='center')
 save(fig,'obstructions','Qualitative summaries of saved fixed-parent mode and response records; no numerical gate score.')
 pv=get('b_pv_scan','/rows');fig,ax=panels(2,(7.2,3.2))
 for ids,label in [(range(5),'Case 2b'),(range(5,10),'Case 5')]:
  x=np.array([pv[i]['PV_masses'][0] for i in ids]);y=np.array([pv[i]['cutoffs'][-1]['refined']['shift'] for i in ids]);ax[0].semilogx(x,y,'o-',label=label)
 xref=np.geomspace(x[0],x[-1],150);ax[0].plot(xref,y[-1]*np.sqrt(xref/x[-1]),'--',color='#777777',label=r'$\sqrt{M_1/\Lambda}$ guide')
 ax[0].set(xlabel=r'$M_1/\Lambda$',ylabel=r'$(\delta c_\gamma^2/c^2)/(\alpha_{\rm QED}/\pi)$',title='Dispersive PV scan');ax[0].legend()
 for i in [10,11]:
  rr=pv[i];ax[1].loglog([r['Q'] for r in rr['cutoffs']],[abs(r['refined']['shift']) for r in rr['cutoffs']],'o-',label='Masses '+str(tuple(rr['PV_masses'])))
 ax[1].set(xlabel=r'Cutoff $Q$ (in $\Lambda$ units)',ylabel='Absolute residual',title=r'Covariant control: $\alpha_\Phi=0$');ax[1].legend(loc='upper right')
 save(fig,'pv_scan','Saved PV-mass and radial-cutoff scans; square-root guide anchored to final Case 5 point.')
 boost=get('c_static_boost','/boosted_pair');loops=get('d_loops','/numerics');fig,ax=panels(2,(7.2,3.3))
 aa=np.linspace(-.04,.04,201);symbols={k:sp.Symbol(k) for k in ['alpha_HL','c_2','c_m','lambda_HL']}
 for field,label in [('relative_kspace_w2',r'$A_v$'),('relative_kspace_w_dot_khat_squared',r'$B_v$')]:
  ex=sp.sympify(boost[field],locals=symbols).subs({symbols['c_2']:1,symbols['c_m']:1,symbols['lambda_HL']:2});ax[0].plot(aa,sp.lambdify(symbols['alpha_HL'],ex,'numpy')(aa),label=label)
 ax[0].set(xlabel=r'$\alpha_{\rm HL}$',ylabel='Boost coefficient',title=r'C2 illustration: $c_m=c_2=1,\ \lambda=2$');ax[0].legend();ax[0].axvline(0,color='#999999',lw=.7)
 for case,marker in [('A','o'),('B','s'),('C','^')]:
  rows=[r for r in loops if r['case']==case and r['radial_order']==128 and r['kappa_reference_units']==1]
  xs=[r['Q'] for r in rows];ys=[r['coefficients_per_eps_loop']['difference_W_minus_psi'] for r in rows];ax[1].plot(xs,ys,marker+'-',label={'A':'D1-i','B':'D1-ii','C':'D1-iii'}[case],ms=5,fillstyle='none')
 ax[1].set_xscale('log');ax[1].set_yscale('symlog',linthresh=.001);ax[1].set_ylim(-.0003,2*max(r['coefficients_per_eps_loop']['difference_W_minus_psi'] for r in loops));ax[1].set(xlabel=r'Cutoff $Q$ (in $\Lambda_Q$ units)',ylabel=r'$(\delta c_W/c_W-\delta c_\psi/c_\psi)/\epsilon_{\rm loop}$',title='D1 loop splitting');ax[1].legend()
 save(fig,'preferred_frame_loops','Left evaluates saved exact boost expressions at stated illustrative parameters; right uses saved refined loops only.')
 dgp=get('e_brane','/DGP_response/quadratures');rs=get('e_brane','/RS_response/quadratures');rad=get('e_brane','/radion_from_parent/scalar_relative_strength');F=get('e_brane','/DGP_response/static_F');fig,ax=panels(3,(7.2,2.7))
 xx=np.geomspace(min(r['r_over_rc'] for r in dgp),max(r['r_over_rc'] for r in dgp),401);Fexpr=sp.sympify(F);Fn=sp.lambdify(sp.Symbol('x'),Fexpr,[{'Si':lambda v:sici(v)[0],'Ci':lambda v:sici(v)[1]},'numpy']);ax[0].loglog(xx,Fn(xx),'-',lw=1.4,zorder=1);ax[0].loglog([r['r_over_rc'] for r in dgp],[r['F_quadrature'] for r in dgp],'o',zorder=2);ax[0].set(xlabel=r'$r/r_c$',ylabel=r'$F(r/r_c)$',title='E1a: DGP crossover')
 ax[1].loglog([r['kr'] for r in rs],[r['delta_Phi'] for r in rs],'o-',label=r'$\delta_\Phi$');ax[1].loglog([r['kr'] for r in rs],[r['delta_Phi']/2 for r in rs],'s--',label=r'$\delta_\Psi$');ax[1].set(xlabel=r'$k_wr$',ylabel='Continuum correction',title='E1b: RS-II');ax[1].legend()
 # Saved scalar strength contains d(x0); replace this field by a plotted proper separation.
 ex=sp.sympify(rad);kw=sp.Symbol('kw');d=sp.Symbol('dplot');ex=ex.replace(lambda z:z.is_Function and str(z.func)=='d',lambda z:d)
 vals={s:(d if str(s)=='d' else 1) for s in ex.free_symbols if s!=d};ex=ex.subs(vals);dd=np.linspace(.03,3,151);strength=sp.lambdify(d,ex,'numpy')(dd)
 ax[2].plot(dd,(1-strength)/(1+strength));ax[2].set(xlabel=r'$k_wH_5$',ylabel=r'$\Psi/\Phi$',ylim=(.45,1.02),title='E1c: massless radion')
 save(fig,'braneworlds','DGP closed-form continuum curve evaluates the saved Ci/Si expression under five saved quadrature markers. RS points are saved quadratures; radion curve evaluates saved scalar strength, with warp scale absorbed into separation.')
 mult=get('e_heat_kernel','/multiplet');pole=get('e_induced_metric','/Hessian_off_axis_and_poles/mass2_squared');fig,ax=panels(2,(7.2,3.1))
 weights=[float(sp.sympify(v)) for v in mult['C2_weights']];ax[0].bar(['Real scalar','Dirac','Maxwell'],weights,color=C[:3]);ax[0].set(ylabel=r'Contribution to $b_W$',title='Every ordinary species has positive weight');ax[0].set_ylim(0,max(weights)*1.2)
 A1=sp.sympify(mult['a1_R_coefficient']);bw=sp.sympify(mult['a2_C2_coefficient']);ell=np.geomspace(.1,100,200)
 for pop,label in [({'N0':1,'Nhalf':0,'N1':0,'xi':0},'Minimal real scalar'),({'N0':0,'Nhalf':1,'N1':0,'xi':0},'Dirac')]:
  subs={sp.Symbol(k):v for k,v in pop.items()};log=sp.Symbol('ell',positive=True);mass=sp.sympify(pole[0]).subs({sp.Symbol('A'):A1,sp.Symbol('C'):bw*log});ratio=sp.simplify(-mass.subs(subs));ax[1].loglog(ell,np.sqrt(sp.lambdify(log,ratio,'numpy')(ell)),label=label)
 ax[1].axhline(1,color='#777777',ls='--',lw=.8);ax[1].set(xlabel=r'$\ell=\ln(\Lambda^2/\mu^2)$',ylabel=r'Local $|m_2|/\Lambda$',title='Truncation diagnostic');ax[1].legend()
 save(fig,'induced_frontier','Saved heat weights and local mass relation evaluated for two explicitly chosen populations. No full nonlocal spectrum is plotted.')
 rays=get('e_probe','/bouncing_ray_checks');vp=get('e_probe','/virial_parent/energy_log_slope');cav=get('e_probe','/rigid_coordinate_cavities');fig,ax=panels(3,(7.2,3.0))
 for p,label in [(1,'Linear rim'),(2,'Area rim')]:
  rows=[r for r in rays if r['p']==p];ax[0].plot([r['gradient']**2*1e6 for r in rows],[(r['ratio']-1)*1e6 for r in rows],'o-',label=label)
 ax[0].set(xlabel=r'$10^6g^2$',ylabel=r'$10^6(\mathcal{R}-1)$',title='Wall-impulse check');ax[0].legend()
 pp,qq,ss=sp.symbols('p q s');expr=sp.sympify(vp);scov=sp.solve(expr-sp.Rational(1,2),ss)[0].subs(qq,1);px=np.linspace(.5,3,150);ax[1].plot(px,sp.lambdify(pp,scov,'numpy')(px));ax[1].set(xlabel=r'Rim exponent $p$',ylabel=r'$s_{\rm cov}$',title=r'Covariant rim: $q=1$');ax[1].axhline(0,color='#999999',lw=.7)
 labels=['Scalar +','Scalar cross','Maxwell +','Maxwell cross']
 for i,key in enumerate(['scalar_plus_fractional_eigenvalues','scalar_cross_fractional_eigenvalues','Maxwell_plus_fractional_eigenvalues','Maxwell_cross_fractional_eigenvalues']):
  for v,multiplicity in cav[key].items():
   for j in range(multiplicity):ax[2].plot(i+(j-(multiplicity-1)/2)*.13,float(sp.sympify(v)),'o',color=C[i],ms=4)
 ax[2].set(xticks=range(4),xticklabels=labels,ylabel=r'$(\delta\omega/\omega)/h$',title='TT boundary spectra');ax[2].tick_params(axis='x',labelrotation=45);ax[2].axhline(0,color='#999999',lw=.6)
 save(fig,'trapped_waves','Saved DOP853 results, analytic virial locus at q=1, and saved scalar/PEC eigenvalues including multiplicities.')
 write(out/'FIGURE_MANIFEST.json',{'baseline':BASE,'renderer_sha256':sha(Path(__file__)),'figures':records,'policy':'Only snapshotted JSON data or explicit evaluations of its analytic expressions; no historical program execution.'})
 print(json.dumps({'figures':len(records)}))
if __name__=='__main__':main()
