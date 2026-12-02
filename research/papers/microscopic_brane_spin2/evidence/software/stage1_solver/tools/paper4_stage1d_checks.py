#!/usr/bin/env python3
"""Independent parent-vertex/Green checks and saved-result convergence diagnostics."""
import argparse,json
from pathlib import Path
import sympy as s
import numpy as np

def enc(v):
    if isinstance(v,s.MatrixBase):return enc(v.tolist())
    if isinstance(v,s.Basic):return str(v)
    if isinstance(v,dict):return {str(k):enc(x) for k,x in v.items()}
    if isinstance(v,(list,tuple)):return [enc(x) for x in v]
    if isinstance(v,np.generic):return v.item()
    return v

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--input',type=Path,required=True);ap.add_argument('--output',type=Path,required=True)
    args=ap.parse_args();cfg=json.loads(args.input.read_text());loops=json.loads(Path(cfg['loops']).read_text());cl=json.loads(Path(cfg['classical']).read_text());out={'base_commit':cfg['base_commit']}
    def emit(key,value):
        out[key]=enc(value);args.output.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out),flush=True)
    q=s.Matrix(s.symbols('qx qy qz',real=True));pp=s.Matrix(s.symbols('P0:3'));ww=s.Matrix(s.symbols('W0:3'))
    external=s.Matrix(s.symbols('e0:3'));amp,ph,delta,a=s.symbols('p_ext phi delta a')
    # Cubic terms by differentiation of the authorized exact Hamiltonian, not
    # recycling the scalar vertex for the optical temporal component.
    fullPi=pp+amp*external
    optical=fullPi.dot(fullPi)/(2*(1+delta)**a)-(s.I*q*ph).dot(fullPi.cross(-s.I*q.cross(ww)))
    vertex=s.diff(optical,amp).subs(amp,0)
    density_vertex=s.diff(vertex,delta).subs(delta,0)*delta
    velocity_vertex=s.diff(vertex,ph)*ph
    PT=s.eye(3)-q*q.T/q.dot(q)
    expected=-a*delta*external.dot(pp)-q.dot(q)*ph*(external.T*PT*ww)[0]
    emit('optical_temporal_vertex',{'direct_H':optical,'parent_cubic_external_p':density_vertex+velocity_vertex,
        'scalar_kernel_times_transverse_projector_residual':s.simplify(density_vertex+velocity_vertex-expected)})
    qrad,c,kap=s.symbols('q c kappa',positive=True)
    # Parse the previously emitted integrands, then carry out new UV limits.
    local={'q':qrad,'E':s.Symbol('E',positive=True),'e':s.Symbol('e',positive=True),'a':s.Symbol('a',real=True)}
    I=s.sympify(loops['loop_integrands']['pp_exchange_residue'],locals=local)
    K=s.sympify(loops['loop_integrands']['gradient_exchange_residue_before_angle'],locals=local)
    T=s.sympify(loops['loop_integrands']['pp_tadpole_residue'],locals=local)
    energy={local['E']:qrad*s.sqrt(1+qrad*qrad),local['e']:c*qrad}
    psi=(T-I-K/(3*c*c))/2
    W=(T-2*I/3-2*K/(3*c*c))/2
    difference=s.factor(W-psi)
    measure=qrad*qrad/(2*s.pi*s.pi)
    emit('UV_and_equality',{'difference_radial_before_measure':difference,
        'pure_advection_difference':s.simplify(difference.subs(local['a'],0).subs(energy)),
        'common_Q4_coefficient':s.simplify(s.limit((measure*psi.subs(local['a'],0).subs(energy))/qrad**3,qrad,s.oo)/4),
        'case_B_difference_Q3_coefficient':s.simplify(s.limit((measure*difference.subs({local['a']:1,c:1}).subs({local['E']:qrad*s.sqrt(1+qrad*qrad),local['e']:qrad}))/qrad**2,qrad,s.oo)/3),
        'case_B_pp_integrand':s.simplify((T-I).subs(local['a'],1).subs(energy))})
    k,R,cs,kappa,cut=s.symbols('k r cs kappa cut',positive=True)
    screened=s.simplify(s.residue(k*s.exp(s.I*k*R)/(cs*cs+kappa*k*k),k,s.I*cs/s.sqrt(kappa))/(2*s.pi*R))
    green=s.integrate(s.exp(-cut*k)*s.sin(k*R)/k,(k,0,s.oo))/(2*s.pi*s.pi*R)
    emit('static_Green_derivation',{'Yukawa_inverse_from_residue':screened,
        'Laplace_inverse_with_Abel_factor':green,'Laplace_inverse_cut_to_zero':s.limit(green,cut,0,dir='+'),
        'operators':'rho0 laplacian phi=-sigma_sink; (cs0^2-kappa_Q laplacian) delta=S_rho. Signs and source coefficients follow the saved parent Euler derivatives.'})
    data=loops['numerics'];conv=[]
    for row in data:
        if row['radial_order']!=128:continue
        other=next(r for r in data if (r['case'],r['Q'],r['kappa_reference_units'],r['radial_order'])==(row['case'],row['Q'],row['kappa_reference_units'],64))
        delta_coeff={sector:{key:row['coefficients_per_eps_loop'][sector][key]-other['coefficients_per_eps_loop'][sector][key] for key in ['delta_Z_omega','delta_Z_k','delta_c_over_c']} for sector in ['W','psi']}
        conv.append({'case':row['case'],'Q':row['Q'],'kappa':row['kappa_reference_units'],'coefficient_change_128_minus_64':delta_coeff,
            'max_residue_vs_2D_absolute':max(abs(x) for x in row['residue_minus_direct'].values())})
    rays=[]
    for power in [1,4]:
      for na in [0.5,-0.5]:
        chosen=[r for r in cl['ray_ODE'] if r['power']==power and r['n_a']==na and r['extent']==800]
        high=next(r for r in chosen if r['A']==0.002);low=next(r for r in chosen if r['A']==0.0005)
        rays.append({'power':power,'n_a':na,'weakening_residual_ratio':(low['ratio']-1)/(high['ratio']-1),
            'high':high['ratio'],'low':low['ratio']})
    emit('convergence',{'loop_checks':conv,'ray_strength_checks':rays,
        'maximum_ray_H_drift':max(r['max_H_drift'] for r in cl['ray_ODE']),
        'maximum_loop_coefficient_refinement_change':max(abs(value) for row in conv for vals in row['coefficient_change_128_minus_64'].values() for value in vals.values()),
        'maximum_residue_direct_difference':max(row['max_residue_vs_2D_absolute'] for row in conv)})
    if not all(np.isfinite(row['max_residue_vs_2D_absolute']) for row in conv):
        raise RuntimeError('Nonfinite comparison; raw quantities emitted.')

if __name__=='__main__':main()
