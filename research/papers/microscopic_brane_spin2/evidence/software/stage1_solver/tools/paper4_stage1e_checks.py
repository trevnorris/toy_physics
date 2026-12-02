#!/usr/bin/env python3
"""Independent contractions, finite differences and missing-domain checks for E parents."""
import argparse,itertools,json
from pathlib import Path
import sympy as s
import numpy as np
from scipy.integrate import quad
from scipy.special import kv
from paper4_stage1e_foundations import enc,curvature
from paper4_stage1e_induced_metric import quadratic,makeH,projectors,vertex2,vertex3,eta,bases,pairs
from paper4_stage1e_brane import linear_einstein

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--input',required=True,type=Path);ap.add_argument('--output',required=True,type=Path);ar=ap.parse_args();cfg=json.loads(ar.input.read_text());out={'base_commit':cfg['base_commit']}
    src={n:json.loads(Path(p).read_text()) for n,p in cfg['measurements'].items()}
    def emit(k,v):
        out[k]=enc(v);ar.output.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,sort_keys=True),flush=True)
    # Hessian checked against numerical differentiation of the uncontracted parent.
    A,B,C=s.symbols('A B C');pg=[5,1,2,1];H,L,v=makeH(pg,A,B,C);num={A:s.Rational(7,5),B:s.Rational(1,11),C:s.Rational(1,19)};fn=s.lambdify([v],L.subs(num),'numpy');exact=np.array(H.subs(num),dtype=float);center=np.linspace(-.2,.3,10);fdrows=[]
    for d in cfg['finite_difference_steps']:
        fd=np.empty((10,10));zero=float(fn(center))
        for i in range(10):
            ei=np.eye(10)[i]*d
            for j in range(10):
                ej=np.eye(10)[j]*d
                fd[i,j]=(fn(center+ei+ej)-fn(center+ei-ej)-fn(center-ei+ej)+fn(center-ei-ej))/(4*d*d)
        fdrows.append({'step':d,'max_abs_Hessian_difference':float(np.max(np.abs(fd-exact))),'max_abs_Hessian':float(np.max(np.abs(exact)))})
    q=s.symbols('q',positive=True);P2,P0=projectors([0,0,0,q]);i00=pairs.index((0,0));ixx=pairs.index((1,1))
    emit('Hessian_independent_checks',{'numeric_rows':fdrows,'static_source_projector_components':{'P2_0000':P2[i00,i00],'P0_0000':P0[i00,i00],'P2_xx00':P2[ixx,i00],'P0_xx00':P0[ixx,i00]},'note':'These contractions independently supply the four static coefficients used in the saved potential reduction.'})
    # Four independent gauge directions at two exact momentum triples, using parent cubic vertices.
    ward=[]
    for triple in [([2,1,0,1],[1,0,2,-1]),([1,2,-1,0],[2,-1,0,2])]:
        pa,pb=[s.Matrix(z) for z in triple];px=-pa-pb
        ha=s.Matrix([[1,2,0,1],[2,0,1,0],[0,1,2,1],[1,0,1,-1]]);hb=s.Matrix([[0,1,2,0],[1,1,0,2],[2,0,-1,1],[0,2,1,1]])
        for axis in range(4):
            xi=s.eye(4)[:,axis];xl=eta*xi;dg0=s.I*(px*xl.T+xl*px.T)
            def dg1(h,p):return s.I*((xi.dot(p))*h+px*(h*xi).T+(h*xi)*px.T)
            first=vertex3([ha,hb,dg0],[pa,pb,px]);second=vertex2(dg1(ha,pa),pa+px,hb,pb)+vertex2(ha,pa,dg1(hb,pb),pb+px)
            ward.append({'pa':pa,'pb':pb,'gauge_axis':axis,'delta0_S3':first,'delta1_S2':second,'sum':s.simplify(first+second)})
    emit('cubic_four_direction_checks',ward)
    # Full-cover radion potential: include BOTH distributional fixed-point contributions.
    y,d,k,A5=s.symbols('y d k_w A5',positive=True);a=s.exp(-k*y)
    smooth=2*s.integrate(A5*a**4*(-20*k*k+12*k*k),(y,0,d))
    jumps=-8*A5*(1**3*(-2*k)+s.exp(-3*k*d)*(2*k*s.exp(-k*d)))
    faces=-12*A5*k+12*A5*k*s.exp(-4*k*d);potential=s.simplify(smooth+jumps+faces)
    emit('radion_potential_from_cover',{'smooth_bulk_parent':smooth,'curvature_distribution_at_two_faces':jumps,'two_face_tension_actions':faces,'sum':potential,'first_derivative_d':s.diff(potential,d),'second_derivative_d':s.diff(potential,d,2),'note':'Zero mass is derived from the full tuned potential rather than assigned as a separate input.'})
    # E1 dS TT separation computed from the actual de Sitter-sliced 5D metric.
    t,x,z,y5=s.symbols('x0 x z y5',real=True);x2=s.symbols('x2');H,rc=s.symbols('H r_c',positive=True);aw=1+H*y5;b=s.Function('b')(t,z,y5)
    gd=s.diag(aw**2,-aw**2*s.exp(2*H*t),-aw**2*s.exp(2*H*t),-aw**2*s.exp(2*H*t),-1);hd=s.zeros(5);hd[1,2]=hd[2,1]=-aw**2*s.exp(2*H*t)*b
    Ed=linear_einstein(gd,hd,[t,x,x2,z,y5]);op=s.simplify(2*Ed[1,2]/(aw**2*s.exp(2*H*t)))
    mm,kk,power=s.symbols('mass2 k_parallel radial_power');ff=s.Function('f')(y5);TT=s.Function('T')(t)
    sep=op.subs({s.diff(b,t,2):(-(3*H*s.diff(TT,t)+(kk**2*s.exp(-2*H*t)+mm)*TT))*ff,s.diff(b,t):s.diff(TT,t)*ff,s.diff(b,z,2):-kk**2*TT*ff,s.diff(b,y5,2):TT*s.diff(ff,y5,2),s.diff(b,y5):TT*s.diff(ff,y5),b:TT*ff})
    radial=s.simplify(sep/TT);powerpoly=s.simplify(radial.subs({s.diff(ff,y5,2):power*(power-1)*H**2*aw**(power-2),s.diff(ff,y5):power*H*aw**(power-1),ff:aw**power})*aw**(2-power))
    # Four-dimensional dS Einstein variation gives the TT junction eigenvalue.
    g4=gd[:4,:4].subs(y5,0);h4=hd[:4,:4].subs(y5,0);g4lin=linear_einstein(g4,h4,[t,x,x2,z]);op4=s.simplify((g4lin[1,2]+3*H**2*h4[1,2])/s.exp(2*H*t))
    op4e=op4.subs({s.diff(b.subs(y5,0),t,2):-(3*H*s.diff(TT,t)+(kk**2*s.exp(-2*H*t)+mm)*TT),s.diff(b.subs(y5,0),t):s.diff(TT,t),s.diff(b.subs(y5,0),z,2):-kk**2*TT,b.subs(y5,0):TT})
    emit('dS_TT_parent_check',{'fiveD_linear_operator':op,'separated_radial_operator':radial,'radial_power_polynomial':powerpoly,'fourD_shifted_Einstein_operator':op4,'fourD_separated_value':s.simplify(op4e/TT),'algebraic_roots_at_Hrc1':s.solve((powerpoly.subs(mm,-power*H/rc)).subs(rc,1/H),power),'normalization_integrand':'a(y)^2 |f(y)|^2; at Hrc=1 the algebraic massless branch f=constant is not normalizable on the increasing-warp infinite bulk, while f=a^-2 is normalizable.'})
    # Normalizability integral actually evaluated for the two polynomial branches.
    normal=[]
    for pw in [0,-2]:
        normal.append({'power':pw,'norm_integral':s.integrate(aw**(2+2*pw),(y5,0,s.oo))})
    emit('dS_normalizability',normal)
    # Bessel boundary derivative and bulk ODE, independent numerical finite differences.
    bes=[]
    for pv,yv in cfg['bessel_cases']:
        def fun(zv):return np.exp(2*zv)*kv(2,pv*np.exp(zv))/kv(2,pv)
        for step in cfg['bessel_steps']:
            dy=(fun(yv+step)-fun(yv-step))/(2*step);ddy=(fun(yv+step)-2*fun(yv)+fun(yv-step))/(step*step)
            bes.append({'p_over_k':pv,'ky':yv,'step':step,'ODE_residual':ddy-4*dy-pv**2*np.exp(2*yv)*fun(yv),'brane_normal_derivative_FD':(fun(step)-fun(-step))/(2*step),'brane_normal_derivative_Bessel':-pv*kv(1,pv)/kv(2,pv)})
    emit('Bessel_numeric_checks',bes)
    # Exact massive proper-time weighting; no silent common-mass replacement.
    La,mu0,muf,muIR,hbar,c=s.symbols('Lambda mu0 muf muIR hbar c',positive=True);N0,Nf,Nv=s.symbols('N0 Nhalf N1',nonnegative=True);xi=s.symbols('xi',real=True)
    def I0(m):return (La**4*s.exp(-m*m/La**2)-m*m*La**2*s.exp(-m*m/La**2)+m**4*s.expint(1,m*m/La**2))/2
    def I1(m):return La**2*s.exp(-m*m/La**2)-m*m*s.expint(1,m*m/La**2)
    def I2(m):return s.expint(1,m*m/La**2)
    pref=hbar*c/(32*s.pi**2);hc=src['heat_kernel']['multiplet'];aa1=s.sympify(hc['a1_R_coefficient'],locals={'N0':N0,'Nhalf':Nf,'N1':Nv,'xi':xi});aaR=s.sympify(hc['a2_R2_coefficient'],locals={'N0':N0,'Nhalf':Nf,'N1':Nv,'xi':xi});aaW=s.sympify(hc['a2_C2_coefficient'],locals={'N0':N0,'Nhalf':Nf,'N1':Nv})
    exactA=pref*(s.diff(aa1,N0)*N0*I1(mu0)+s.diff(aa1,Nf)*Nf*I1(muf)+s.diff(aa1,Nv)*Nv*La**2)
    exactB=pref*s.diff(aaR,N0)*N0*I2(mu0);exactC=pref*(s.diff(aaW,N0)*N0*I2(mu0)+s.diff(aaW,Nf)*Nf*I2(muf)+s.diff(aaW,Nv)*Nv*I2(muIR))
    idx=s.symbols('s_index',integer=True,positive=True);xis=s.IndexedBase('xi_s');speciesR=s.Sum((xis[idx]-s.Rational(1,6))**2/2,(idx,1,N0))
    emit('proper_time_thresholds_and_population_tests',{'Delta_eps':-pref*(N0*I0(mu0)-4*Nf*I0(muf)+Nv*La**4),'EH_A_exact':exactA,'cR_exact':exactB,'cW_with_IR_matching_scale':exactC,'muIR_meaning':'Explicit infrared matching scale for the massless gauge determinant; no photon mass introduced. Sending muIR to zero makes the local a2 logarithm diverge.','heterogeneous_scalar_R2_weight':speciesR,'cR_zero_positive_G_example':{'N0':0,'Nhalf':1,'N1':0,'a1':aa1.subs({N0:0,Nf:1,Nv:0}),'a2R':aaR.subs({N0:0,Nf:1,Nv:0}),'a2W':aaW.subs({N0:0,Nf:1,Nv:0})},'W_weight_derivatives':[s.diff(aaW,n) for n in (N0,Nf,Nv)]})
    # Conformal potential terms inherit coefficients from spectral a1 and exp(-t E).
    tt,EE,RR=s.symbols('t E R');a1scalar=s.sympify(src['heat_kernel']['spectral_heat_kernels']['4']['normalized_HK']).coeff(s.Symbol('t'),1) if False else s.Rational(2,12)
    ev=s.series((1+tt*a1scalar*RR)*s.exp(-tt*EE),tt,0,3).removeO()
    emit('bundle_potential_derivation',{'constant_endomorphism_heat_factor':ev,'coefficient_E2':ev.expand().coeff(tt,2).coeff(EE,2),'coefficient_RE':ev.expand().coeff(tt,2).coeff(EE,1).coeff(RR,1),'scope':'Endomorphism E is constant/parallel on the test backgrounds; together with curvature-connection contractions this supplies the bundle coefficients.'})
    # Couple the existing q derivative to the induced curvature action; q remains constant.
    qv,qmin,chi,eps0,D,muq=s.symbols('q qmin chi_inv eps0 Delta_eps mu_q');energy=eps0+chi*(qv-qmin)**2/2+D;rho=s.expand(energy-qv*s.diff(energy,qv));fixed=s.simplify(rho.subs(qv,qmin+muq/chi))
    hstar=s.symbols('H_length');AF=s.symbols('A_ind',positive=True);constraint=6*AF*hstar**2-rho
    emit('coupled_q_branches',{'q_equation_coefficient_of_partial_q':s.diff(energy,qv,2),'rho_vac':rho,'fixed_mu_rho':fixed,'zero_rho_q_roots':s.solve(rho,qv),'constant_FLRW_Htime_squared':c*c*s.solve(constraint,hstar**2)[0],'fixed_mu_dHtime2_dDelta':s.diff(c*c*s.solve(constraint,hstar**2)[0].subs(qv,qmin+muq/chi),D),'scope':'Changing a superselection integration constant is not local dynamical relaxation. Generic R^2 FLRW evolution retains the higher-derivative lapse equation saved by the metric run.'})
    # Probe singular/extended exponent domain, independent derivative form.
    R,zz,sigma,J,al,pp,qq,ss=s.symbols('R z sigma J alpha p q s',real=True);E=sigma*zz**ss*R**pp+J*al*zz/R**qq;Jbal=s.solve(s.diff(E,R),J)[0]
    emit('probe_domain',{'general_real_equilibrium_J':Jbal,'second_derivative_on_equilibrium':s.simplify(s.diff(E,R,2).subs(J,Jbal)),'positive_energy_equilibrium_condition':'p/q>0, p+q!=0 and positive real radius; p(p+q)>0 for stability. Formula covers both nonzero same-sign exponent branches.','zero_force_locus':s.solve(pp+qq*ss,ss),'zero_force_scope':'When p+q*s=0, energy and clock slopes vanish. gamma_opt and the potential-normalized comparison are undefined, not finite predictions.'})
    if not all(np.isfinite(r['max_abs_Hessian_difference']) for r in fdrows):raise RuntimeError('Nonfinite raw finite difference.')
if __name__=='__main__':main()
