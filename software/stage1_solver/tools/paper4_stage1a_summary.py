#!/usr/bin/env python3
"""Complete principal/vertex algebra and reduce the saved standalone results."""
import argparse, hashlib, json
from pathlib import Path
import sympy as s
import numpy as np


def main():
    ap=argparse.ArgumentParser(); ap.add_argument('--input',type=Path,required=True); ap.add_argument('--output',type=Path,required=True)
    args=ap.parse_args(); cfg=json.loads(args.input.read_text()); data={k:json.loads(Path(v).read_text()) for k,v in cfg['inputs'].items()}
    out={'base_commit':cfg['base_commit']}
    # Constant tilted A1 matter actions, with scalar and Maxwell Hessians.
    cb,st,mu0,mp=s.symbols('c_b s_tilt mu_0 mu_psi',positive=True); w,kx,kz=s.symbols('omega k_x k_z',real=True)
    g=s.diag(cb**2,-1,-1,-1-st**2); gi=g.inv(); vol=s.sqrt(-g.det()/cb**2); apot=s.Matrix(s.symbols('A_t A_x A_y A_z',real=True)); kval=s.Matrix([-w,kx,0,kz])
    fm=kval*apot.T-apot*kval.T
    Lm=-vol*sum(gi[i,a]*gi[j,b]*fm[i,j]*fm[a,b] for i in range(4) for j in range(4) for a in range(4) for b in range(4))/(4*mu0)
    Hm=s.hessian(Lm,list(apot)); amp=s.symbols('psi_amplitude',real=True)
    Ls=vol*((kval.T*gi*kval)[0]-mp**2)*amp**2/2
    out['A1_matter']={'scalar_operator':str(s.factor(s.diff(Ls,amp,2))),
      'Maxwell_four_component_Hessian':str(Hm),'Maxwell_gauge_null':str((Hm*kval).applyfunc(s.simplify)),
      'Maxwell_temporal_gauge_det':str(s.factor(Hm[1:4,1:4].det())),
      'induced_inverse_metric':str(gi)}
    # General parent geometry coefficients and arbitrary matter jets, through u^2.
    z=s.symbols('z'); G=s.Matrix(3,3,lambda i,j:s.Symbol(f'G{i}{j}',real=True)); Ut=s.Matrix(s.symbols('ut0 ut1 ut2',real=True))
    Utd=s.Matrix(3,3,lambda i,j:s.Symbol(f'utd{i}{j}',real=True)); Gd=[s.Matrix(3,3,lambda i,j:s.Symbol(f'udd{i}{min(j,l)}{max(j,l)}',real=True)) for l in range(3)]
    F=s.eye(3)-z*G; J=F.det(); Fi=F.inv(); C=Fi*Fi.T; EA=(s.eye(3)-F.T*F)/2; p1,p2=s.symbols('p1 p2',real=True)
    A=J*C; B=F.T*F/J+p1*s.trace(EA)*s.eye(3)+p2*EA; v=Fi*z*Ut
    coeff=lambda mat,n:mat.diff(z,n).subs(z,0).applyfunc(s.simplify)/s.factorial(n)
    ac=[coeff(A,j) for j in range(3)]; bc=[coeff(B,j) for j in range(3)]; vc=[coeff(v,j) for j in range(3)]
    jc=[s.factor(s.diff(J,z,j).subs(z,0)/s.factorial(j)) for j in range(3)]
    vgd=[s.zeros(3),s.zeros(3),s.zeros(3)]
    for col in range(3):
        column=Fi*z*Utd[:,col]+Fi*z*Gd[col]*Fi*z*Ut
        for j in (1,2): vgd[j][:,col]=coeff(column,j)
    pt,ps,cp,om,rp,muem,eps=s.symbols('psi_t psi c_psi omega_psi rho_psi mu_EM eps_EM',real=True)
    pg=s.Matrix(s.symbols('psi_x psi_y psi_z',real=True)); W=s.Matrix(s.symbols('W0 W1 W2',real=True)); Wt=s.Matrix(s.symbols('Wt0 Wt1 Wt2',real=True))
    Wd=s.Matrix(3,3,lambda i,j:s.Symbol(f'Wd{i}{j}',real=True)); curl=s.Matrix([Wd[2,1]-Wd[1,2],Wd[0,2]-Wd[2,0],Wd[1,0]-Wd[0,1]])
    Jp=sum(jc[j]*z**j for j in range(3)); Ap=sum((ac[j]*z**j for j in range(3)),s.zeros(3)); Bp=sum((bc[j]*z**j for j in range(3)),s.zeros(3))
    vp=sum((vc[j]*z**j for j in range(3)),s.zeros(3,1)); vgp=sum((vgd[j]*z**j for j in range(3)),s.zeros(3))
    # These are the Lorentzian parent matter expressions with derived geometry series.
    Lpsi=rp*(Jp*(pt+vp.dot(pg))**2-cp**2*(pg.T*Ap*pg)[0]-om**2*Jp*ps**2)/2
    lie=Wt+Wd*vp+vgp.T*W; Lw=muem*(lie.T*Ap*lie)[0]/2-(curl.T*Bp*curl)[0]/(2*eps)
    out['general_vertices']={'J_coefficients':list(map(str,jc)),'A_coefficients':list(map(str,ac)),'B_coefficients':list(map(str,bc)),
      'v_coefficients':list(map(str,vc)),'grad_v_coefficients':list(map(str,vgd)),
      'scalar_cubic':str(s.diff(Lpsi,z).subs(z,0)),'scalar_quartic':str(s.diff(Lpsi,z,2).subs(z,0)/2),
      'W_cubic':str(s.diff(Lw,z).subs(z,0)),'W_quartic':str(s.diff(Lw,z,2).subs(z,0)/2)}
    # Arbitrary transverse strain including off-diagonal birefringence.
    ex,ey,ez,exy=s.symbols('ex ey ez exy',real=True); es=s.Matrix([[ex,exy,0],[exy,ey,0],[0,0,ez]])
    F=s.eye(3)-z*es; J=F.det(); Ee=(s.eye(3)-F.T*F)/2; AA=J*F.inv()*F.inv().T
    BB=F.T*F/J+p1*s.trace(Ee)*s.eye(3)+p2*Ee; cross=s.Matrix([[0,-1,0],[1,0,0],[0,0,0]])
    two=(cross.T*BB*cross)[:2,:2]; kinetic=AA[:2,:2]
    correction=(kinetic.inv()*two).diff(z).subs(z,0).applyfunc(s.simplify)
    out['general_transverse_cone']={'linear_c2_matrix':str(correction),'eigenvalues':[str(v) for v in correction.eigenvals()]}
    # Simplify only the previously computed A2 series coefficients (no replay).
    modes=data['a2']['modes']; kvals=s.symbols('k',positive=True)
    series=[]
    for text in modes['transverse_small_k']:
        expr=s.sympify(text).removeO(); kk=next(v for v in expr.free_symbols if str(v)=='k')
        series.append({str(j):str(s.simplify(s.expand(expr).coeff(kk,j))) for j in (0,2,4)})
    out['A2_transverse_small_k_coefficients']=series
    # Exact on-shell Fourier pair kernel with lattice dispersion and its pole residue.
    P,Bcoef,L,mm,ell,q2=s.symbols('P B L mu_el ell_lat q2',positive=True)
    pair_kernel=-(P+Bcoef*q2)**2/(L+mm*ell**2*q2)
    out['scalar_screened_pair']={'Fourier_kernel_before_Gaussian':str(pair_kernel),
      'Yukawa_pole_residue_in_q2':str(s.simplify(s.limit((q2+L/(mm*ell**2))*pair_kernel,q2,-L/(mm*ell**2)))),
      'screening_length_squared':str(mm*ell**2/L)}
    # Angle-dependent W-packet interaction from saved strain, not a target power law.
    strain=s.sympify(data['a2']['far_static']['axisymmetric_strain']); symbols={str(v):v for v in strain.free_symbols}; cost=s.symbols('cos_theta',real=True); R=s.symbols('R',positive=True)
    values={'x':R*s.sqrt(1-cost**2),'y':0,'zz':R*cost,'P_perp':-1,'P_parallel':s.Rational(3,4),'lambda_el':2,'mu_el':1}
    uangle=s.factor((-strain[0,0]-strain[1,1]+s.Rational(3,4)*strain[2,2]).subs({v:values[str(v)] for v in strain.free_symbols})*-1)
    out['curl_angle_example']={'parameters':'P_perp=-1, P_parallel=3/4, lambda_el=2, mu_el=1; divide physical P by pi^(3/2) W_amp^2 a_p/eps_EM.',
      'U_R3':str(s.simplify(uangle*R**3)),
      'values':[{'cos_theta':float(v),'U_R3':float((uangle*R**3).subs(cost,v))} for v in [0,s.Rational(1,2),s.sqrt(2)/2,1]]}
    out['validation']={'dimension_rows':len(data['checks']['dimensions']['terms']),
      'dimension_residuals':[v['minus_energy_density'] for v in data['checks']['dimensions']['terms']],
      'generic_direction_maximum_difference':data['checks']['generic_direction_modes']['maximum_difference'],
      'maximum_refined_vertex_abs_error':max(v['direct_parent_variations'][-1][key] for v in data['checks']['loop_vertex_direct_parent_checks'] for key in ['cubic_abs_error','quartic_abs_error']),
      'maximum_loop_quadrature_change':max(v for r in data['loops']['numerical'] for v in r['refinement_abs_change'].values())}
    out['source_sha256']=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    args.output.write_text(json.dumps(out,indent=2)+'\n'); print(json.dumps(out,sort_keys=True),flush=True)
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    fig,ax=plt.subplots(2,3,figsize=(13,7.7)); wave=np.linspace(0,2.2,160)
    for text,label in zip(data['a1']['omega_squared_roots'],['healthy embedding','negative-residue branch']):
        expr=s.sympify(text); kval=next(v for v in expr.free_symbols if str(v)=='k_z')
        fixed={'c_b':1,'sigma_b':1,'kappa_K':1,'s_tilt':0,'k_x':0,'k_y':0}
        expr=expr.subs({v:fixed[str(v)] for v in expr.free_symbols if str(v) in fixed})
        ax[0,0].plot(wave,s.lambdify(kval,expr,'numpy')(wave),label=label)
    ax[0,0].axhline(0,color='gray',lw=.7)
    ax[0,0].set(title='A1: flat embedding, κ = σ = cᵦ = 1',xlabel='k',ylabel='ω²'); ax[0,0].legend(fontsize=8)
    K=s.sympify(modes['stiffness_matrix']); syms={str(v):v for v in K.free_symbols}; numeric={name:val for name,val in cfg['mode_parameters'].items() if name in syms}
    fun=s.lambdify(syms['k'],K.subs({syms[n]:v for n,v in numeric.items()}),'numpy')
    eig=np.array([np.linalg.eigvalsh(np.array(fun(kv),dtype=float)) for kv in wave]); eigenfreq=np.sqrt(np.maximum(eig,0))
    for i in range(6): ax[0,1].plot(wave,eigenfreq[:,i],lw=1.4,alpha=.75)
    ax[0,1].set(title='A2: six elastic/rotation modes',xlabel='k',ylabel='ω'); ax[0,1].text(.03,.96,'two transverse pairs; two longitudinal',transform=ax[0,1].transAxes,va='top',fontsize=8)
    ca=np.linspace(0,1,150); ang=s.lambdify(cost,s.simplify(uangle*R**3),'numpy'); ax[0,2].plot(ca,ang(ca)); ax[0,2].axhline(0,color='gray',lw=.7)
    ax[0,2].set(title='A2: curl-packet interaction is directional',xlabel='cos θ (separation to packet axis)',ylabel='U R³ / normalized stress²')
    ee=np.linspace(-.03,.03,100); pe=s.sympify(data['a2']['propagation']['W_isotropic_fractional_speed_coefficient']); pv={'p1':.2,'p2':.1}; rayfactor=float(pe.subs({v:pv[str(v)] for v in pe.free_symbols}))
    sf=float(s.sympify(data['a2']['propagation']['scalar_c2_linear_z']))/2
    ax[1,0].plot(ee,sf*ee,label='scalar ray'); ax[1,0].plot(ee,rayfactor*ee,label='curl ray, p₁=.2, p₂=.1'); ax[1,0].plot(ee,np.zeros_like(ee),label='rest scalar oscillator')
    ax[1,0].set(title='A2: isotropic strain response',xlabel='isotropic strain',ylabel='fractional speed / frequency shift'); ax[1,0].legend(fontsize=8)
    cases=data['loops']['numerical']; xs=np.arange(len(cases)); ps=[r['refined']['delta_cpsi2_over_cpsi2'] for r in cases]; ws=[r['refined']['delta_cgamma2_over_cgamma2'] for r in cases]
    ax[1,1].bar(xs-.18,ps,.36,label='scalar'); ax[1,1].bar(xs+.18,ws,.36,label='curl'); ax[1,1].set_xticks(xs,['1','2','3','4','5'])
    ax[1,1].set(title='Vacuum loop derivative coefficients',xlabel='parameter case in manifest',ylabel='δc²/c² per ħΛ⁴/(ρel cT)'); ax[1,1].legend(fontsize=8)
    ax[1,2].axis('off'); ax[1,2].text(0,1,'Fixed actions; no new sectors\n\n20 energy-density terms checked\nGeneric-k mode residual: %.2g\nDirect vertex error: %.2g\nQuadrature change: %.2g\n\nClassical prescribed packets\nQuantum loops: zero-temperature\nSubstrate time throughout\nUnreviewed working results' % (out['validation']['generic_direction_maximum_difference'],out['validation']['maximum_refined_vertex_abs_error'],out['validation']['maximum_loop_quadrature_change']),va='top',fontsize=10)
    fig.tight_layout(); fig.savefig(cfg['figure_output'],dpi=170); plt.close(fig)


if __name__=='__main__': main()
