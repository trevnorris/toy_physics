#!/usr/bin/env python3
"""Phonon loops from D1's authorized G=0 canonical reduction, plus full-W IR diagnostic.

All speeds normalized to cs0, momenta to the stated reference Lambda_Q. Results
are coefficients of eps_loop. No regulator subtraction or target-value guards.
"""
import argparse,json
from pathlib import Path
import numpy as np
import sympy as s
from numpy.polynomial.legendre import leggauss

def serial(v):
    if isinstance(v,s.MatrixBase):return serial(v.tolist())
    if isinstance(v,s.Basic):return str(v)
    if isinstance(v,dict):return {k:serial(x) for k,x in v.items()}
    if isinstance(v,(list,tuple)):return [serial(x) for x in v]
    if isinstance(v,np.generic):return v.item()
    return v

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--input',type=Path,required=True);ap.add_argument('--output',type=Path,required=True)
    args=ap.parse_args();cfg=json.loads(args.input.read_text());out={'base_commit':cfg['base_commit']}
    def emit(key,value):
        out[key]=serial(value);args.output.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out),flush=True)
    d,a,b,c,kap=s.symbols('delta a b c kappa',real=True)
    psit,p=s.symbols('psi_t p');pg=s.Matrix(s.symbols('psi_d0:3'));v=s.Matrix(s.symbols('v0:3'))
    nr,ncp,nm,ne=s.symbols('n_rhopsi n_cpsi n_mu n_eps')
    LP=(1+d)**nr*((psit+v.dot(pg))**2-c**2*(1+d)**(2*ncp)*pg.dot(pg))/2
    dotpsi=s.solve(s.diff(LP,psit)-p,psit)[0]
    HP=s.simplify((p*psit-LP).subs(psit,dotpsi))
    Pi=s.Matrix(s.symbols('Pi0:3'));B=s.Matrix(s.symbols('curlW0:3'))
    HW=Pi.dot(Pi)/(2*(1+d)**nm)+c**2*B.dot(B)*(1+d)**(-ne)/2-v.dot(Pi.cross(B))
    scale=s.symbols('s');fluid_scale={d:scale*d,**{x:scale*x for x in v}}
    hpsi=s.series(HP.subs(fluid_scale),scale,0,3).removeO().expand()
    hw=s.series(HW.subs(fluid_scale),scale,0,3).removeO().expand()
    gphi=s.Matrix(s.symbols('phi_d0:3'));gd=s.Matrix(s.symbols('delta_d0:3'))
    Hph=(1+d)*gphi.dot(gphi)/2+d*d/2+kap*gd.dot(gd)/(2*(1+d))
    phonon_expansion=s.series(Hph.subs({d:scale*d,**{x:scale*x for x in list(gphi)+list(gd)}}),scale,0,5).removeO().expand()
    emit('parent_expansion',{'scalar_configuration_parent':LP,'scalar_Legendre_solution':dotpsi,'scalar_exact_H':HP,
        'scalar_H_cubic':hpsi.coeff(scale,1),'scalar_H_quartic':hpsi.coeff(scale,2),
        'optical_exact_reduced_H':HW,'optical_H_cubic':hw.coeff(scale,1),'optical_H_quartic':hw.coeff(scale,2),
        'phonon_parent_H_gamma_p_2':Hph,'phonon_expansion':phonon_expansion,
        'canonical_convention':'L_ph=-delta dot(phi)-H_ph; L_probe=p dot(psi)-H_psi or Pi_T dot(W_T)-H_W. Background rho0=cs0=Lambda_reference=1, hbar=eps_loop.',
        'case_reduction':'For all requested cases b=n_rhopsi+2 n_cpsi=-n_eps=0. Scalar a=n_rhopsi and optical a=n_mu. General density vertices above are not discarded before expansion.'})
    nu,q,E,e=s.symbols('nu q E e',positive=True)
    A=1+kap*q*q
    # Inverse kernels from the actual quadratic Hamiltonians plus their canonical
    # symplectic terms (Fourier exp(i nu tau)); rho's canonical sign is negative.
    ph_fields=s.Matrix(s.symbols('d_q phi_q'));probe_fields=s.Matrix(s.symbols('p_q psi_q'))
    Hph_quad=s.diff(phonon_expansion,scale,2).subs(scale,0)/2
    Kph=s.diag(s.diff(Hph_quad,d,2)+s.diff(Hph_quad,gd[0],2)*q*q,
               s.diff(Hph_quad,gphi[0],2)*q*q)+s.Matrix([[0,-nu],[nu,0]])
    Kprobe=s.Matrix([[1,nu],[-nu,c*c*q*q]])
    Gph=Kph.inv();Gprobe=Kprobe.inv()
    emit('free_propagators',{'phonon_kernel':Kph,'phonon_covariance':Gph,'probe_kernel_p_psi':Kprobe,'probe_covariance':Gprobe,
        'optical_transverse':'Each spatial covariance is multiplied by P_T(q). Regular transverse denominator nu^2+c_gamma0^2 q^2. No W_L propagator in the authorized G=0 sector.'})
    # Parent-derived external-p vertices, at zero external momentum, using explicit
    # plane-wave gradients. Keep azimuthal dependence through the transverse projector.
    z,az=s.symbols('z az',real=True);qhat=s.Matrix([s.sqrt(1-z*z)*s.cos(az),s.sqrt(1-z*z)*s.sin(az),z]);qvec=q*qhat
    delta_amp,phi_amp,pex,pin,psiin=s.symbols('delta_amp phi_amp p_ext p_int psi_int')
    Hp3=hpsi.coeff(scale,1).subs({nr:a,ncp:-a/2})
    plane=Hp3.subs({d:delta_amp,p:pex+pin,**{v[i]:s.I*qvec[i]*phi_amp for i in range(3)},**{pg[i]:-s.I*qvec[i]*psiin for i in range(3)}})
    v_p=s.simplify(s.diff(plane,pex).subs(pex,0))
    coupling=s.Matrix([[s.simplify(s.diff(v_p,h,y)) for y in [pin,psiin]] for h in [delta_amp,phi_amp]])
    # Evaluate covariances at independent positive energies before the residue sum.
    GP=s.Matrix([[q*q,nu],[-nu,E*E/(q*q)]])/(nu*nu+E*E)
    GM=s.Matrix([[e*e,nu],[-nu,1]])/(nu*nu+e*e) # probe momentum -nu
    exchange_pp=s.factor(sum(coupling[i,j]*coupling[k,l]*GP[i,k]*GM[j,l] for i in range(2) for j in range(2) for k in range(2) for l in range(2)))
    # The external scalar gradient couples via -p v.grad psi. The optical one
    # comes from -v.(Pi cross curl W); both are differentiated from their parents.
    external_grad=s.symbols('external_k');extpsi=s.symbols('psi_ext');extW=s.symbols('W_ext')
    ext_e=s.Matrix([1,0,0]);ext_k=s.Matrix([0,0,external_grad]);pi_in=s.Matrix(s.symbols('Pint0:3'))
    scalar_grad_vertex=s.simplify(s.diff(Hp3.subs({d:0,p:pin,**{v[i]:s.I*qvec[i]*phi_amp for i in range(3)},**{pg[i]:s.I*ext_k[i]*extpsi for i in range(3)}}),extpsi))
    optical_grad_vertex=s.simplify(s.diff(hw.coeff(scale,1).subs({d:0,**{Pi[i]:pi_in[i] for i in range(3)},**{v[i]:s.I*qvec[i]*phi_amp for i in range(3)},**{B[i]:(s.I*ext_k.cross(ext_e)*extW)[i] for i in range(3)}}),extW))
    optical_vec=s.Matrix([s.simplify(s.diff(optical_grad_vertex,phi_amp,pi_in[i])/external_grad) for i in range(3)])
    projector=s.eye(3)-qhat*qhat.T
    angular=lambda expr:s.simplify(s.integrate(s.expand(expr),(az,0,2*s.pi))/(2*s.pi))
    p_weight=angular((ext_e.T*projector*ext_e)[0])
    w_weight=angular((optical_vec.T*projector*optical_vec)[0]/q**2)
    scalar_weight=angular(s.simplify((scalar_grad_vertex/(pin*phi_amp*external_grad*q))**2))
    weights={'W_p':s.integrate(p_weight,(z,-1,1))/2,'W_gradient':s.integrate(w_weight,(z,-1,1))/2,'psi_gradient':s.integrate(scalar_weight,(z,-1,1))/2}
    exchange_kk=s.factor(q*q*GP[1,1]*GM[0,0])
    tad_coeff=s.diff(hpsi.coeff(scale,2).subs({nr:a,ncp:-a/2}),p,2,d,2)/2
    tad_integrand=s.factor(tad_coeff*GP[0,0])
    def residue_integral(expr):
        return s.factor(s.I*(s.residue(expr,nu,s.I*E)+s.residue(expr,nu,s.I*e)))
    pp_rad=residue_integral(exchange_pp)
    kk_rad=residue_integral(exchange_kk)
    tad_rad=s.factor(s.I*s.residue(tad_integrand,nu,s.I*E))
    emit('loop_integrands',{'external_p_parent_vertex':v_p,'coupling_matrix':coupling,
        'scalar_external_gradient_vertex':scalar_grad_vertex,'optical_external_gradient_vertex':optical_grad_vertex,
        'azimuthal_W_p_weight':p_weight,'azimuthal_W_gradient_weight':w_weight,'azimuthal_scalar_gradient_weight':scalar_weight,
        'solid_angle_averaged_weights':weights,'pp_exchange_frequency':exchange_pp,'gradient_exchange_frequency_before_angle':exchange_kk,
        'pp_tadpole_frequency':tad_integrand,'pp_exchange_residue':pp_rad,'gradient_exchange_residue_before_angle':kk_rad,'pp_tadpole_residue':tad_rad,
        'measure':'integral_0^Q q^2 dq/(2 pi^2) integral_-infty^infty dnu/(2 pi); E=q sqrt(1+kappa q^2), e=c_probe q.',
        'effective_action_signs':'Gamma_pp=1+tadpole-exchange; Gamma_qq=c^2 k^2-weight*gradient_exchange*k^2. delta Z_omega=-delta Gamma_pp, delta Z_k=delta Gamma_qq/(c^2 k^2); delta c/c=(delta Z_k-delta Z_omega)/2.'})
    # Unprojected original L_W diagnostic, not an extra regulator prescription.
    kx,ky,kz,px,py,pz,omega_ext=s.symbols('kx ky kz px py pz omega_ext',real=True)
    kv=s.Matrix([kx,ky,kz]);pv=s.Matrix([px,py,pz]);qv=-kv-pv;pn=s.sqrt(pv.dot(pv));internal=pv/pn
    ext=s.Matrix(s.symbols('Wext0:3'));int_amp=s.Symbol('Wint_amp');ph_amp=s.Symbol('phi_amp')
    # Lie derivative part of the original parent for a zero-frequency longitudinal internal W.
    lie_internal=-(qv.dot(pv)*internal+qv*qv.dot(internal))*int_amp*ph_amp
    original_cubic=(-s.I*omega_ext*ext).dot(lie_internal)
    vertex_vector=s.Matrix([s.simplify(s.diff(original_cubic,ext[i],int_amp,ph_amp)/(-s.I*omega_ext)) for i in range(3)])
    ir_tensor=s.simplify(vertex_vector*vertex_vector.T)
    transverse=s.eye(3)-kv*kv.T/kv.dot(kv)
    ir_test={kx:0,ky:0,kz:s.Rational(1,5),px:1,py:s.Rational(7,10),pz:s.Rational(2,5)}
    emit('unprojected_IR',{'original_parent_zero_internal_frequency_cubic':original_cubic,'longitudinal_vertex_vector':vertex_vector,
        'squared_vertex_tensor':ir_tensor,'transverse_contraction_residual':s.simplify(transverse*ir_tensor*transverse),
        'example_tensor':ir_tensor.subs(ir_test),'frequency_behavior':'The internal W_L propagator is 1/(mu nu^2). At finite external omega,k the nonzero longitudinal tensor multiplies a finite phonon propagator at nu=0, giving an unregulated integral dnu/nu^2. No cutoff assigned.',
        'scope':'This singular tensor is proportional to omega_ext^2 k_i k_j (four external derivatives); its transverse contraction vanishes. Do not mistake it for a divergence in the leading transverse two-derivative coefficients.'})
    fpp=s.lambdify((nu,q,E,e,a),exchange_pp,'numpy');fkk=s.lambdify((nu,q,E,e),exchange_kk,'numpy');ftad=s.lambdify((nu,q,E,a),tad_integrand,'numpy')
    rpp=s.lambdify((q,E,e,a),pp_rad,'numpy');rkk=s.lambdify((q,E,e),kk_rad,'numpy');rtad=s.lambdify((q,E,a),tad_rad,'numpy')
    records=[]
    for case in cfg['cases']:
      for kval,Q in [(1.,qcut) for qcut in cfg['Q']]+[(0.,1.)]:
       for resolution in cfg['quadrature_orders']:
        nodes,w=leggauss(resolution);qs=(nodes+1)*Q/2;qw=w*Q/2
        ev=qs*np.sqrt(1+kval*qs*qs);cv=case['speed_ratio'];probe=cv*qs;av=case['a']
        measure=qw*qs*qs/(2*np.pi*np.pi)
        pp=float(np.sum(measure*rpp(qs,ev,probe,av)));kk=float(np.sum(measure*rkk(qs,ev,probe)));tad=float(np.sum(measure*rtad(qs,ev,av)))
        nn,nw=leggauss(2*resolution);t=(nn+1)/2;tw=nw/2;scale=np.sqrt(ev*probe)[:,None]
        nus=scale*np.tan(np.pi*t[None,:]/2);jac=scale*np.pi/2/np.cos(np.pi*t[None,:]/2)**2
        freq_weights=jac*tw[None,:]/np.pi # +/- nu, dnu/(2pi)
        qq=qs[:,None];ee=ev[:,None];ep=probe[:,None]
        pp2=float(np.sum(measure*np.sum(freq_weights*fpp(nus,qq,ee,ep,av),axis=1)))
        kk2=float(np.sum(measure*np.sum(freq_weights*fkk(nus,qq,ee,ep),axis=1)))
        tad2=float(np.sum(measure*np.sum(freq_weights*ftad(nus,qq,ee,av),axis=1)))
        states={}
        for name,wp,wg in [('psi',1.,float(weights['psi_gradient'])),('W',float(weights['W_p']),float(weights['W_gradient']))]:
            Gp=tad-wp*pp;Gk=-wg*kk
            states[name]={'delta_Gamma_pp':Gp,'delta_Gamma_qq_over_k2':Gk,'delta_Z_omega':-Gp,'delta_Z_k':Gk/cv**2,
                'delta_c_over_c':(Gp+Gk/cv**2)/2}
        # Background tadpole from the phonon zero-point energy, not subtracted.
        density_shift_fixed_mu=-float(np.sum(measure*qs*qs/(4*ev)))
        states['difference_W_minus_psi']=states['W']['delta_c_over_c']-states['psi']['delta_c_over_c']
        records.append({'case':case['name'],'speed_ratio':cv,'a':av,'b':0,'kappa_reference_units':kval,'Q':Q,'radial_order':resolution,
            'nu_order':2*resolution,'pp_exchange':pp,'gradient_exchange_before_angle':kk,'pp_tadpole':tad,
            'direct_2D':{'pp':pp2,'gradient':kk2,'tadpole':tad2},'residue_minus_direct':{'pp':pp-pp2,'gradient':kk-kk2,'tadpole':tad-tad2},
            'coefficients_per_eps_loop':states,'phonon_delta_rho_over_rho_fixed_mu_per_eps_loop':density_shift_fixed_mu,
            'additional_common_speed_shift_if_fixed_mu':case['n_c']*density_shift_fixed_mu})
    emit('numerics',records)
    rr=s.symbols('rho_uniform',positive=True)
    background_omega=s.sqrt(rr*q*q+kap*q**4)
    emit('background_and_units',{'phonon_zero_point_density_derivative':s.diff(background_omega/2,rr).subs(rr,1),
        'ensemble':'Reported two-point shifts are the 1PI coefficients at specified physical rho0. At fixed classical mu_chem=h0, the phonon one-point term additionally shifts rho0; the raw shift is emitted, not subtracted. Its common n_c delta_rho contribution is displayed separately for the requested equal matter/optical exponents.',
        'kappa_zero_comparison':'The kappa=0 rows keep the positive-kappa reference Lambda_Q and eps_loop as units before turning off dispersion; no healing length is assigned to kappa=0 itself.',
        'UV':'No counterterm or mass/frequency subtraction. Hard spatial cutoff with unbounded Euclidean frequency; scaling and perturbative validity must be assessed from the emitted coefficients.'})
    # Numerical finite differences of parent density vertices at two steps.
    fd=[]
    for av in [0,1]:
      for step in [0.001,0.0005]:
        exact3=s.diff(HP,p,2,d).subs({d:0,nr:av,ncp:-s.Rational(av,2)})
        exact4=s.diff(HP,p,2,d,2).subs({d:0,nr:av,ncp:-s.Rational(av,2)})
        # d/d(delta) and d^2/d(delta)^2 of H_pp=(1+delta)^(-a).
        first=((1+step)**(-av)-(1-step)**(-av))/(2*step)
        second=((1+step)**(-av)-2+(1-step)**(-av))/step**2
        fd.append({'a':av,'step':step,'parent_Hpp_first':first,'symbolic_first':exact3,'parent_Hpp_second':second,'symbolic_second':exact4})
    emit('finite_difference_vertex_controls',fd)
    if not all(np.isfinite(row['pp_exchange']) and np.isfinite(row['gradient_exchange_before_angle']) and np.isfinite(row['pp_tadpole']) for row in records):
        raise RuntimeError('Nonfinite loop quadrature result; raw quantities emitted.')

if __name__=='__main__':main()
