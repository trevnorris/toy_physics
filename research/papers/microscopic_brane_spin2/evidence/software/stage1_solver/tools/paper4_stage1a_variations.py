#!/usr/bin/env python3
"""Full-parent mechanical variation and time-dependent source control."""
import argparse,hashlib,json
from pathlib import Path
import sympy as s
from sympy.calculus.euler import euler_equations


def main():
    ap=argparse.ArgumentParser(); ap.add_argument('--input',type=Path,required=True); ap.add_argument('--output',type=Path,required=True)
    args=ap.parse_args(); cfg=json.loads(args.input.read_text()); out={}
    t,x,y,z=s.symbols('t x y z',real=True); coords=[t,x,y,z]; xs=[x,y,z]; eps=s.symbols('eps',real=True)
    u=s.Matrix([s.Function(f'u{i}')(*coords) for i in range(3)]); th=s.Matrix([s.Function(f'theta{i}')(*coords) for i in range(3)])
    rho,lam,mu,ell,Ir,Kr,Kd,kc=s.symbols('rho_el lambda_el mu_el ell_lat I_rot K_rot K_div_theta kappa_c',positive=True)
    G=s.Matrix(3,3,lambda i,j:s.diff(u[i],xs[j])); F=s.eye(3)-eps*G; J=F.det(); Fi=F.inv(); v=Fi*eps*u.diff(t); E=(s.eye(3)-F.T*F)/2
    curl=lambda vec:s.Matrix([sum(s.LeviCivita(i,j,k)*s.diff(vec[k],xs[j]) for j in range(3) for k in range(3)) for i in range(3)])
    lap=s.Matrix([sum(s.diff(ui,xi,2) for xi in xs) for ui in u]); divth=sum(s.diff(th[i],xs[i]) for i in range(3))
    parent=rho*J*v.dot(v)/2-lam*s.trace(E)**2/2-mu*s.trace(E*E)-mu*ell**2*eps**2*lap.dot(lap)/2
    parent+=eps**2*(Ir*th.diff(t).dot(th.diff(t))/2-Kr*curl(th).dot(curl(th))/2-Kd*divth**2/2-kc*(th-curl(u)/2).dot(th-curl(u)/2)/2)
    quadratic=s.diff(parent,eps,2).subs(eps,0)/2
    mass=s.hessian(quadratic,list(u.diff(t))+list(th.diff(t)))
    Sj=s.Matrix(3,3,lambda i,j:s.Function(f'S{i}{j}')(*coords)); P=s.Matrix([s.Function(f'P{i}')(*coords) for i in range(3)])
    linear_source=sum(Sj[i,j]*G[i,j] for i in range(3) for j in range(3))+P.dot(u.diff(t))
    source_EL=[eq.lhs for eq in euler_equations(linear_source,list(u),coords)]
    elastic_EL=[s.expand(eq.lhs) for eq in euler_equations(quadratic,list(u)+list(th),coords)]
    out['A2_full_parent_quadratic']=str(quadratic)
    out['A2_mass_hessian_from_rho_J_v2']=str(mass)
    out['A2_mechanical_EL']=[str(v) for v in elastic_EL]
    out['A2_source_EL']=[str(v) for v in source_EL]
    # Fourier transform the variational equations themselves.
    om,k=s.symbols('omega k',real=True); amps=s.Matrix(s.symbols('ux uy uz tx ty tz',real=True)); fields=list(u)+list(th)
    substitutions={}
    for eq in elastic_EL:
        for der in eq.atoms(s.Derivative):
            if der.expr not in fields: continue
            factor=amps[fields.index(der.expr)]
            for variable,count in der.variable_count:
                factor*=({t:-s.I*om,x:0,y:0,z:s.I*k}[variable])**count
            substitutions[der]=factor
    equations=[eq.xreplace(substitutions).subs(dict(zip(fields,amps))) for eq in elastic_EL]
    matrix=s.Matrix(6,6,lambda i,j:s.factor(s.diff(equations[i],amps[j])))
    out['A2_Fourier_EL_matrix']=str(matrix)
    out['A2_transverse_EL_determinant']=str(s.factor(matrix.extract([0,4],[0,4]).det()))
    # The time-source coefficient is varied before its period average is taken.
    rp,cp,wm=s.symbols('rho_psi c_psi omega_psi',positive=True); psi,pt=s.symbols('psi psi_t',real=True); pg=s.Matrix(s.symbols('px py pz',real=True))
    Lp=rp*J*((pt+v.dot(pg))**2-cp**2*(pg.T*Fi*Fi.T*pg)[0]-wm**2*psi**2)/2
    Lp1=s.diff(Lp,eps).subs(eps,0); current=s.Matrix([s.simplify(s.diff(Lp1,s.diff(u[i],t))) for i in range(3)])
    a,A,wp=s.symbols('a_p psi_amp omega_p',positive=True); packet=A*s.exp(-(x*x+y*y+z*z)/(2*a*a))*s.cos(wp*t)
    pc=current.subs({pt:s.diff(packet,t),**dict(zip(pg,[s.diff(packet,xx) for xx in xs]))})
    averaged=[s.simplify(s.integrate(s.diff(pc[i],t),(t,0,2*s.pi/wp))*wp/(2*s.pi)) for i in range(3)]
    out['A2_scalar_time_source_current']=str(current); out['A2_scalar_period_average_time_source']=list(map(str,averaged))
    # General A1 higher-derivative currents, derived from its recorded exact parent.
    a1=json.loads(Path(cfg['a1_input']).read_text()); LV=s.sympify(a1['vacuum_parent']); symbols={str(v):v for v in LV.free_symbols}
    momentum=[s.diff(LV,symbols[name]) for name in ['p_t','p_x','p_y','p_z']]
    Q={f'{i}{j}':str(s.diff(LV,symbols[f'h_{i}{j}'])/(1 if i==j else 2)) for i in range(4) for j in range(i,4)}
    out['A1_general_variational_P_mu']=list(map(str,momentum)); out['A1_general_variational_Q_munu']=Q
    out['A1_EL_assembly']='E_w=-partial_mu P_mu+partial_mu partial_nu Q_munu, summing both off-diagonal entries; Q is symmetric.'
    out['base_commit']=cfg['base_commit']; out['source_sha256']=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    args.output.write_text(json.dumps(out,indent=2)+'\n'); print(json.dumps(out,sort_keys=True),flush=True)


if __name__=='__main__': main()
