#!/usr/bin/env python3
"""Differentiate the supplied D1 parent; emit dimensions, Euler coefficients and spectrum.

No field is projected out. The longitudinal/gauge diagnostic is computed from
the same parent as the other sectors, before interpretation in the report.
"""
import argparse
import json
from pathlib import Path
import sympy as s
import numpy as np


def enc(value):
    if isinstance(value, s.MatrixBase):
        return [[enc(v) for v in row] for row in value.tolist()]
    if isinstance(value, s.Basic):
        return str(value)
    if isinstance(value, dict):
        return {k: enc(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [enc(v) for v in value]
    return value


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--input', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    cfg = json.loads(args.input.read_text())
    out = {'base_commit': cfg['base_commit'], 'parent': 'fixed D1, no projection or additional field'}

    def emit(key, data):
        out[key] = enc(data)
        args.output.write_text(json.dumps(out, indent=2) + '\n')
        print(json.dumps(out, sort_keys=True), flush=True)

    # Dimensions use exponents in (M,L,T,Q); expressions mirror parent products.
    E = s.Matrix([1, -1, -2, 0])
    dim = {k: s.Matrix(v) for k, v in {
        'rho': [1,-3,0,0], 'phi': [0,2,-1,0], 'v': [0,1,-1,0],
        'mu_chem': [0,2,-2,0], 'kappa_Q': [0,4,-2,0],
        'sigma_sink': [1,-3,-1,0], 'W': [0,-1,0,1],
        'mu_EM': [1,1,0,-2], 'eps_EM': [-1,-3,2,2],
        'rho_psi': [1,-1,0,0], 'psi': [0,0,0,0],
        'omega_psi': [0,0,-1,0], 'speed': [0,1,-1,0],
        'hbar': [1,2,-1,0]}.items()}
    dx, dt = s.Matrix([0,-1,0,0]), s.Matrix([0,0,-1,0])
    dims = {
        'rho_phi_dot': dim['rho']+dim['phi']+dt,
        'rho_v_squared': dim['rho']+2*dim['v'],
        'u': E, 'mu_chem_rho': dim['mu_chem']+dim['rho'],
        'quantum_pressure': dim['kappa_Q']-dim['rho']+2*(dim['rho']+dx),
        'sink': dim['sigma_sink']+dim['phi'],
        'W_kinetic': dim['mu_EM']+2*(dim['W']+dt),
        'W_curl': -dim['eps_EM']+2*(dim['W']+dx),
        'psi_kinetic': dim['rho_psi']+2*(dim['psi']+dt),
        'psi_gradient': dim['rho_psi']+2*dim['speed']+2*(dim['psi']+dx),
        'psi_mass': dim['rho_psi']+2*dim['omega_psi']+2*dim['psi']}
    xi = dim['kappa_Q']/2-dim['speed']
    emit('dimensions', {'basis': ['M','L','T','Q'], 'field_dimensions': dim,
        'density_terms': dims, 'density_residuals': {k: v-E for k,v in dims.items()},
        'xi_Q': xi, 'Lambda_Q': -xi,
        'eps_loop': dim['hbar']-dim['rho']-dim['speed']-4*xi,
        'Lie_terms': [dim['W']+dt,dim['v']+dim['W']+dx,dim['W']+dim['v']+dx]})

    r,r0,cs,cg,cp,rp0,mu0,eps0,om0 = s.symbols('rho rho0 cs0 cg0 cp0 rhopsi0 muEM0 epsEM0 omega0', positive=True)
    kq,gp,u0,h0,chem,sink = s.symbols('kappa_Q gamma_p u0 h0 mu_chem sigma_sink', real=True)
    nm,ne,nr,ncp,no = s.symbols('n_mu n_eps n_rhopsi n_cpsi n_omega', real=True)
    phit,ps,psit = s.symbols('phi_t psi psi_t', real=True)
    v = s.Matrix(s.symbols('v0:3', real=True))
    dr = s.Matrix(s.symbols('rho_d0:3', real=True))
    W = s.Matrix(s.symbols('W0:3', real=True))
    Wt = s.Matrix(s.symbols('Wt0:3', real=True))
    dp = s.Matrix(s.symbols('psi_d0:3', real=True))
    dv = s.Matrix(3,3,lambda i,j: s.Symbol(f'v{i}_d{j}', real=True))
    dW = s.Matrix(3,3,lambda i,j: s.Symbol(f'W{i}_d{j}', real=True))
    mu = mu0*(r/r0)**nm
    eps = eps0*(r/r0)**ne
    rp = rp0*(r/r0)**nr
    cps = cp*(r/r0)**ncp
    oms = om0*(r/r0)**no
    energy = u0+h0*(r-r0)+cs**2*r0/(gp*(gp-1))*((r/r0)**gp-1-gp*(r/r0-1))
    lie = Wt+dW*v+dv.T*W
    conv = psit+v.dot(dp)
    curl = s.Matrix([dW[2,1]-dW[1,2],dW[0,2]-dW[2,0],dW[1,0]-dW[0,1]])
    LF = -r*(phit+v.dot(v)/2)-(energy-chem*r)-kq*dr.dot(dr)/(2*r)+sink*s.Symbol('phi')
    LW = mu*lie.dot(lie)/2-curl.dot(curl)/(2*eps)
    LP = rp*(conv**2-cps**2*dp.dot(dp)-oms**2*ps**2)/2
    L = LF+LW+LP
    partial = lambda expr,seq: s.Matrix([s.diff(expr,x) for x in seq])
    emit('parent_variation', {
        'fluid_parent': LF, 'optical_parent': LW, 'scalar_parent': LP,
        'enthalpy_from_u': s.simplify(s.diff(energy,r)),
        'sound_squared_from_u': s.simplify(r*s.diff(energy,r,2)),
        'uniform_rho_EL': s.simplify(s.diff(LF,r).subs({r:r0,phit:0,**{x:0 for x in list(v)+list(dr)}})),
        'u0_derivative_of_rho_EL': s.diff(LF,r,u0),
        'density_local_EL': s.diff(L,r),
        'density_gradient_momentum': partial(L,dr),
        'phi_time_momentum': s.diff(L,phit),
        'phi_space_momentum': partial(L,v),
        'phi_second_space_momentum': s.Matrix(3,3,lambda i,j:s.diff(L,dv[i,j])),
        'W_time_momentum': partial(L,Wt),
        'W_local_EL': partial(L,W),
        'W_space_momentum': s.Matrix(3,3,lambda i,j:s.diff(L,dW[i,j])),
        'psi_local_EL': s.diff(L,ps), 'psi_time_momentum': s.diff(L,psit),
        'psi_space_momentum': partial(L,dp),
        'Euler_operator_convention': 'L_f - d_t L_fdot - d_i L_f,i + d_i d_j L_f,ij; dv_ij=d_j d_i phi; both ordered indices summed.'})

    # Exact identity using arbitrary coordinate functions, not assumed irrotational.
    t,x,y,z=s.symbols('t x y z', real=True)
    xx=[x,y,z];coords=(t,x,y,z)
    chi=s.Function('chi')(*coords)
    vf=[s.Function(f'v{i}')(*coords) for i in range(3)]
    dchi=s.Matrix([s.diff(chi,q) for q in xx])
    dc=s.diff(chi,t)+sum(vf[j]*s.diff(chi,xx[j]) for j in range(3))
    identity=s.Matrix([s.expand(s.diff(dchi[i],t)+sum(vf[j]*s.diff(dchi[i],xx[j])+dchi[j]*s.diff(vf[j],xx[i]) for j in range(3))-s.diff(dc,xx[i])) for i in range(3)])
    dcjet=s.Matrix(s.symbols('grad_Dt_chi0:3'))
    lam=s.symbols('gauge_parameter')
    gauge_change=s.expand(mu*(lie+lam*dcjet).dot(lie+lam*dcjet)/2-mu*lie.dot(lie)/2)
    mom=[s.Function(f'Pi{i}')(*coords) for i in range(3)]
    flux=[s.Function(f'E{i}')(*coords) for i in range(3)]
    curlE=[s.diff(flux[2],y)-s.diff(flux[1],z),s.diff(flux[0],z)-s.diff(flux[2],x),s.diff(flux[1],x)-s.diff(flux[0],y)]
    W_euler=[-s.diff(mom[i],t)-sum(s.diff(vf[j]*mom[i],xx[j]) for j in range(3))+sum(mom[j]*s.diff(vf[i],xx[j]) for j in range(3))-curlE[i] for i in range(3)]
    gauss=sum(s.diff(mom[i],xx[i]) for i in range(3))
    divEL=sum(s.diff(W_euler[i],xx[i]) for i in range(3))
    transport_check=s.simplify(s.expand(divEL+s.diff(gauss,t)+sum(s.diff(vf[i]*gauss,xx[i]) for i in range(3))))
    # Simple exact pure-gradient test at v=0, starting from zero W.
    kk=s.symbols('k',positive=True)
    chi_test=t*s.cos(kk*z)
    Wtest=s.Matrix([s.diff(chi_test,q) for q in xx])
    test_density=s.simplify(mu0*s.diff(Wtest,t).dot(s.diff(Wtest,t))/2)
    test_gauss=s.simplify(sum(s.diff(mu0*s.diff(Wtest[i],t),xx[i]) for i in range(3)))
    emit('gauge', {'Lie_gradient_identity_residual': identity,
        'kinetic_action_change': gauge_change,
        'velocity_Hessian_W': s.hessian(L,list(Wt)),
        'velocity_Hessian_W_determinant': s.factor(s.hessian(L,list(Wt)).det()),
        'divergence_EL_plus_transport_of_div_Pi': transport_check,
        'test_chi':chi_test, 'test_W':Wtest,'test_L_W':test_density,'test_div_Pi':test_gauss,
        'conserved_quantity': 'G=div(Pi), Pi=mu_EM D_t^Lie W; d_t G+div(v G)=0 follows from W EL, without imposing G=0.'})

    # Fourier Hessian from the parent quadratic amplitude products; odd derivatives
    # use +/- Fourier pairs to retain the canonical rho-phi off-diagonal sign.
    freq=s.symbols('omega',real=True)
    kval=s.Matrix(s.symbols('kx ky kz',real=True))
    fields=s.Matrix(s.symbols('delta_rho delta_phi Wx Wy Wz psi_amp'))
    dual=s.Matrix(s.symbols('bar_rho bar_phi bar_Wx bar_Wy bar_Wz bar_psi'))
    q2=kval.dot(kval)
    # Bilinear polarization of the expanded parent; no equations inserted.
    tau=s.symbols('tau')
    equilibrium={r:r0,chem:h0}
    Wkin=s.hessian(L,list(Wt)).subs(r,r0)
    Wgrad=s.hessian(L,list(dW)).subs(r,r0)
    # Full L has v-dependent terms; evaluate other fluctuations at zero.
    zero={a:0 for a in list(v)+list(dv)+list(W)+list(Wt)+list(dW)+list(dp)+[ps,psit]+list(dr)}
    Wkin=Wkin.subs(zero)
    Wgrad=Wgrad.subs(zero)
    gwplus=s.Matrix([s.I*kval[j]*fields[2+i] for i in range(3) for j in range(3)])
    gwminus=s.Matrix([-s.I*kval[j]*dual[2+i] for i in range(3) for j in range(3)])
    phi_density=s.diff(L,r,phit).subs(r,r0)
    bilinear=phi_density*(-s.I*freq)*dual[0]*fields[1]+phi_density*(s.I*freq)*dual[1]*fields[0]
    bilinear+=s.diff(L,r,2).subs(zero).subs({r:r0,phit:0})*dual[0]*fields[0]
    bilinear+=(-s.I*kval*dual[0]).dot(s.hessian(L,list(dr)).subs(r,r0)*(s.I*kval*fields[0]))
    bilinear+=(-s.I*kval*dual[1]).dot(s.hessian(L,list(v)).subs(zero).subs(r,r0)*(s.I*kval*fields[1]))
    bilinear+=(s.I*freq*dual[2:5,0]).dot(Wkin*(-s.I*freq*fields[2:5,0]))+(gwminus.T*Wgrad*gwplus)[0]
    bilinear+=s.diff(L,psit,2).subs(r,r0)*freq**2*dual[5]*fields[5]
    bilinear+=(-s.I*kval*dual[5]).dot(s.hessian(L,list(dp)).subs(zero).subs(r,r0)*(s.I*kval*fields[5]))
    bilinear+=s.diff(L,ps,2).subs(r,r0)*dual[5]*fields[5]
    matrix=s.Matrix(6,6,lambda i,j:s.simplify(s.diff(bilinear,dual[i],fields[j])))
    axial=matrix.subs({kval[0]:0,kval[1]:0,kval[2]:kk})
    dispersion=s.factor(axial.det())
    numeric={r0:2.,cs:1.1,cp:1.7,mu0:1.3,eps0:0.8,rp0:0.9,om0:0.6,kq:0.4,kk:0.7,freq:0.91}
    direction=np.array([1.,2.,4.]);direction/=np.linalg.norm(direction)
    seed=np.array([1.,0.,0.]);e1=seed-direction*np.dot(seed,direction);e1/=np.linalg.norm(e1);e2=np.cross(direction,e1)
    rot=np.column_stack([e1,e2,direction]);lift=np.eye(6);lift[2:5,2:5]=rot
    mn=np.array(axial.subs(numeric),dtype=complex)
    gn=np.array(matrix.subs({kval[i]:0.7*direction[i] for i in range(3)}).subs(numeric),dtype=complex)
    cross=float(np.max(np.abs(gn-lift@mn@lift.T)))
    emit('quadratic_spectrum', {'coordinate_order': list(fields),'Fourier_convention': 'exp(i k.x-i omega t)',
        'matrix_generic':matrix,'matrix_axial':axial,'axial_determinant':dispersion,
        'rho_phi_poles':s.solve(s.det(axial[:2,:2]),freq**2),
        'W_longitudinal_entry':axial[4,4],
        'W_transverse_poles':s.solve(axial[2,2],freq**2),
        'psi_poles':s.solve(axial[5,5],freq**2),
        'generic_k_numeric_matrix_real':gn.real.tolist(),
        'generic_k_numeric_matrix_imag':gn.imag.tolist(),
        'axial_rotation_max_absolute_residual':cross})

    # A compatible zero-G state that immediately leaves div W=0. All data are
    # initial jets of the fixed parent; no gauge-restoring field or force is added.
    amp,kv=s.symbols('v_amp k_v',real=True)
    vexample=s.Matrix([0,0,amp*s.sin(kv*z)])
    Wexample=s.Matrix([0,0,s.Integer(1)])
    lie_transport=s.Matrix([sum(vexample[j]*s.diff(Wexample[i],xx[j])+Wexample[j]*s.diff(vexample[j],xx[i]) for j in range(3)) for i in range(3)])
    dotW=-lie_transport  # Pi=0 initially, thus G=0, but div dotW need not vanish.
    emit('transverse_sector', {'v_initial':vexample,'W_initial':Wexample,
        'div_W_initial':sum(s.diff(Wexample[i],xx[i]) for i in range(3)),
        'Pi_initial':s.simplify(mu0*(dotW+lie_transport)),
        'W_dot_initial_from_Pi_zero':dotW,
        'time_derivative_div_W':s.simplify(sum(s.diff(dotW[i],xx[i]) for i in range(3)))})
    # Only finite arithmetic is guarded; no physics result is a pass/fail target.
    if not np.isfinite(gn).all() or not np.isfinite(cross):
        raise RuntimeError('Nonfinite Hessian check; raw quantities emitted.')


if __name__=='__main__':
    main()
