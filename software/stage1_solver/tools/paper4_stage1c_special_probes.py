#!/usr/bin/env python3
"""Degenerate loci, literal Maxwell characteristics, and independent static checks."""
import argparse,json
from pathlib import Path
import numpy as np
import sympy as s
from paper4_stage1c_parent import PAIRS,sym,c1_matrix,c2_matrix,parameters,schur
from paper4_stage1c_tensor import encode

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--input',type=Path,required=True);ap.add_argument('--output',type=Path,required=True)
    args=ap.parse_args();cfg=json.loads(args.input.read_text());out={'base_commit':cfg['base_commit']}
    def emit():args.output.write_text(json.dumps(encode(out),indent=2)+'\n');print(json.dumps(encode(out)),flush=True)
    w,k=s.symbols('omega k',real=True,nonzero=True);p1,p2=parameters();axis=s.Matrix([0,0,k])
    H1,_,_=c1_matrix(axis,w,p1);H2,_,_=c2_matrix(axis,w,p2)
    basis=s.Matrix([[1,0,0,0,1,0],[-1,0,0,0,1,0],[0,0,0,0,0,1],[0,1,0,0,0,0],[0,0,1,0,0,0],[0,0,0,1,0,0]])
    H1=s.diag(basis,s.ones(1)).T*H1*s.diag(basis,s.ones(1));H2=s.diag(basis,s.eye(4)).T*H2*s.diag(basis,s.eye(4))
    small1=H1.extract([4,6],[4,6]);small2=H2.extract([4,8,9],[4,8,9]);deg=[]
    for le in [s.Rational(1,3),1]:
        mat=small1.subs(p1['lam'],le);deg.append({'model':'C1','lambda':le,'scalar_kernel':mat,'determinant':s.factor(mat.det()),'omega_poles':s.solve(mat.det(),w*w)})
    for lh,al in [(s.Rational(1,3),s.Symbol('alpha_HL',real=True)),(1,s.Symbol('alpha_HL',real=True)),(s.Symbol('lambda_HL',real=True),0),(s.Rational(1,3),2)]:
        mat=small2.subs({p2['lam']:lh,p2['alpha']:al});deg.append({'model':'C2','lambda':lh,'alpha':al,'scalar_kernel':mat,'determinant':s.factor(mat.det()),'omega_poles':s.solve(mat.det(),w*w)})
    out['degenerate_scalar_blocks']=deg
    # Extra all-frequency nullity on potential-free scalar or vector subspaces.
    extra=[]
    samples={w:s.Rational(7,10),k:1,p1['rho']:1,p1['KB']:1,p1['KR']:0,p1['Kric']:0,p2['M2']:1,p2['c2']:1,p2['UV']:1}
    for name,mat,sub in [('C1_trace_Weyl',H1,{p1['lam']:s.Rational(1,3),p1['gam']:1}),('C2_anisotropic_Weyl',H2,{p2['lam']:s.Rational(1,3),p2['alpha']:2,p2['b1']:0,p2['b2']:0}),('C2_time_gauge',H2,{p2['lam']:1,p2['alpha']:0,p2['b1']:s.Rational(1,5),p2['b2']:s.Rational(1,7)})]:
        evaluated=mat.subs(samples).subs(sub);extra.append({'locus':name,'nullity':evaluated.cols-evaluated.rank(),'nullspace':evaluated.nullspace()})
    out['extra_nullities']=extra;emit()
    # Maxwell Fourier parent on an arbitrary constant diagonal spatial metric and shift.
    gx,gy,gz,N,cg,mu=s.symbols('g_x g_y g_z N_lapse c_gamma mu_0',positive=True)
    nx,ny,nz=s.symbols('Nx_cov Ny_cov Nz_cov',real=True);A0,Ax,Ay,Az=s.symbols('A0 Ax Ay Az',real=True)
    g=s.diag(gx,gy,gz);iv=g.inv();shift=iv*s.Matrix([nx,ny,nz]);A=s.Matrix([Ax,Ay,Az]);E=w*A-axis*A0;B=axis.cross(A)
    F=s.Matrix(3,3,lambda i,j:sum(s.LeviCivita(i,j,l)*B[l] for l in range(3)));electric=E-shift.cross(B)
    parent=N*s.sqrt(g.det())/(2*mu)*((electric.T*iv*electric)[0]/(cg**2*N**2)-sum(iv[i,l]*iv[j,m]*F[i,j]*F[l,m] for i in range(3) for j in range(3) for l in range(3) for m in range(3))/2)
    photonH=s.hessian(parent,[Ax,Ay,A0,Az]);reduced=schur(photonH,[0,1],[2])
    pol=[s.factor(reduced[i,i]) for i in range(2)];roots=[s.solve(q,w) for q in pol]
    out['Maxwell_characteristic']={'parent':parent,'full_H':photonH,'Gauss_eliminated_transverse_H':reduced,'polarization_roots':roots,
        'photon_gauge_null':photonH*s.Matrix([0,0,w,k]),
        'scalar_inverse_principal_metric':s.BlockMatrix([[s.ones(1)/N**2,-shift.T/N**2],[-shift/N**2,shift*shift.T/N**2-cg**2*iv]]).as_explicit(),
        'qualification':'Scalar principal metric substitutes c_psi for c_gamma. Rest mass changes scalar dispersion, not its characteristic cone.'};emit()
    # Complete time-gauge locus: fix Nz=0 in addition to spatial gauge and compare to generic limit.
    cm=p2['c2'];ep,wx,wz=s.symbols('v_order wx wz',real=True);speed2=ep**2*(wx**2+wz**2);gam=1/s.sqrt(1-speed2/cm**2)
    # Source weights below are read from the independently differentiated L_pp result.
    static=json.loads(Path(cfg['static_input']).read_text());sx=static['boosted_pair']['source_per_mass_from_parent']
    mapping={'c_m':cm,'velocity_order':ep,'wx':wx,'wz':wz}
    source=s.Matrix([s.sympify(row[0],locals=mapping) for row in sx]);J=s.diag(basis,s.eye(4)).T*source
    poleH=H2.subs({p2['lam']:1,p2['alpha']:0,p2['b1']:0,p2['b2']:0,w:ep*k*wz});ix=[0,1,4,6,7,9]
    eff=s.factor(-(J.extract(ix,[0]).T*poleH.extract(ix,ix).inv()*J.extract(ix,[0]))[0]);eff=s.factor(s.series(eff,ep,0,3).removeO())
    generic=s.sympify(static['boosted_pair']['Lint_Fourier_per_m1m2'],locals={**mapping,'M_eff2':p2['M2'],'c_2':cm,'alpha_HL':p2['alpha'],'lambda_HL':p2['lam'],'k':k})
    generic=s.factor(generic.subs(p2['alpha'],0));lim=s.factor(s.limit(generic,p2['lam'],1))
    # Test pp gauge-source conservation directly on the generated weights.
    j=source[6:9,0];T=sym([2*source[i] if i<3 else source[i] for i in range(6)]);E=-source[9]
    out['time_gauge_locus_pair']={'direct_gauge_fixed':eff,'generic_limit':lim,'difference':s.factor(eff-lim),
       'pp_spatial_continuity':(ep*k*wz*j-T*axis).applyfunc(s.factor),'pp_energy_continuity':s.factor(ep*k*wz*E-cm**2*axis.dot(j))};emit()
    # Independent finite-difference check of the static quadratic functional and force derivative.
    checks=[];base={p2['M2']:1.2,p2['c2']:0.8,p2['UV']:1.6,p2['lam']:1.4,p2['alpha']:0.7,p2['b1']:0.13,p2['b2']:0.17,k:1.1,w:0}
    hs=np.array(H2.extract([4,9],[4,9]).subs(base),float);src=np.array([0.,-0.02]);solution=np.linalg.solve(hs,-src)
    def action(z):return 0.5*z@hs@z+src@z
    for delta in cfg['fd_steps']:
        grad=np.array([(action(solution+delta*np.eye(2)[i])-action(solution-delta*np.eye(2)[i]))/(2*delta) for i in range(2)])
        checks.append({'kind':'static_functional_FD','step':delta,'solution':solution.tolist(),'gradient_residual':grad.tolist()})
    # Evaluate the exact isotropic ray coefficients from saved parent derivatives.
    foundations=json.loads(Path(cfg['foundations_input']).read_text());a,n=s.symbols('h_iso n',real=True)
    q=foundations['probes'];ee=s.sympify(q['isotropic_EM_electric_coefficient']);bb=s.sympify(q['isotropic_EM_magnetic_coefficient'])
    ratio=s.factor(bb/ee);out['isotropic_EM_speed_squared']=ratio
    out['checks']=checks;emit()
    if not all(np.isfinite(v) for row in checks for v in row['gradient_residual']):raise RuntimeError('Nonfinite static check; emitted.')

if __name__=='__main__':main()
