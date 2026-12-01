#!/usr/bin/env python3
"""Four-base units, finite-source tails, generic-direction modes and parent finite differences."""
import argparse, hashlib, json
from pathlib import Path
import numpy as np
import sympy as s


def main():
    ap=argparse.ArgumentParser(); ap.add_argument('--input',type=Path,required=True); ap.add_argument('--output',type=Path,required=True)
    args=ap.parse_args(); cfg=json.loads(args.input.read_text()); out={}
    dims={k:s.Matrix(v) for k,v in cfg['dimensions'].items()}; ed=s.Matrix([1,-1,-2,0]); zero=s.zeros(4,1)
    rows=[]
    def dimrow(name,factors):
        value=sum((power*dims[key] for key,power in factors.items()),zero.copy())
        rows.append({'term':name,'factors':factors,'dimension':list(value),'minus_energy_density':list(value-ed)})
    dimrow('A1 tension',{'sigma_b':1}); dimrow('A1 curvature_squared',{'kappa_K':1,'L':-2})
    dimrow('A1 scalar spatial gradient',{'psi_A1':2,'L':-2}); dimrow('A1 scalar time gradient',{'psi_A1':2,'T':-2,'c_b':-2})
    dimrow('A1 scalar mass',{'mu_psi':2,'psi_A1':2}); dimrow('A1 Maxwell spatial',{'mu0':-1,'Ai':2,'L':-2}); dimrow('A1 Maxwell temporal',{'mu0':-1,'Ai':2,'T':-2,'c_b':-2})
    dimrow('A2 elastic kinetic',{'rho_el':1,'u':2,'T':-2}); dimrow('A2 Lamé trace',{'lambda_el':1}); dimrow('A2 shear',{'mu_el':1})
    dimrow('A2 lattice dispersion',{'mu_el':1,'ell_lat':2,'u':2,'L':-4}); dimrow('A2 rotation inertia',{'I_rot':1,'T':-2})
    dimrow('A2 rotation curl',{'K_rot':1,'L':-2}); dimrow('A2 rotation divergence',{'K_div':1,'L':-2}); dimrow('A2 Cosserat',{'kappa_c':1})
    dimrow('A2 scalar kinetic',{'rho_psi':1,'T':-2}); dimrow('A2 scalar gradient',{'rho_psi':1,'c_psi':2,'L':-2}); dimrow('A2 scalar mass',{'rho_psi':1,'omega_psi':2})
    dimrow('A2 W kinetic including Lie transport',{'mu0':1,'W':2,'T':-2}); dimrow('A2 W curl including photoelastic terms',{'eps0':-1,'W':2,'L':-2})
    out['dimensions']={'basis':['M','L','T','Q'],'Theta':'dimensionless radians','registry':cfg['dimensions'],'terms':rows,
       'A1_F0i_terms':[list(dims['Ai']-dims['T']),list(dims['A0']-dims['L'])],
       'eps_mu_minus_cb_inverse_squared':list(dims['eps0']+dims['mu0']+2*dims['c_b']),
       'A1_metric_component_rule':'[g_mu_nu]=L^2/[x_mu x_nu]; the determinant divided by c_b^2 is dimensionless. K_mu_nu=w_mu_nu/sqrt(D) gives K^mu_nu K_mu_nu dimension L^-2.',
       'A2_geometric_factors':'F,J,e,theta,p1,p2 dimensionless; v_el=L/T; each Lie term has [W]/T.',
       'quantum_loop_strength':list(dims['hbar']-4*dims['L']-dims['rho_el']-dims['c_T'])}
    # Exact scalar Gaussian transform and on-shell energy at ell_lat=0.
    a,A,rp,cp,om,wp,lam,mu,R=s.symbols('a_p psi_amp rho_psi c_psi omega_psi omega_p lambda_el mu_el R',positive=True)
    xx=s.Matrix(s.symbols('x y z',real=True)); qq=s.Matrix(s.symbols('qx qy qz',real=True)); r2=xx.dot(xx); q2=qq.dot(qq)
    ft=s.pi**s.Rational(3,2)*a**3*s.exp(-a*a*q2/4)
    def FTpoly(poly):
        result=0
        for powers,coeff in s.Poly(s.expand(poly),list(xx)).terms():
            term=ft
            for j,p in enumerate(powers): term=s.I**p*s.diff(term,qq[j],p)
            result+=coeff*term
        return s.simplify(result)
    sources={}
    for label,average,freq in [('oscillating',s.Rational(1,2),wp),('static',s.Integer(1),s.Integer(0))]:
        # The same parent-generated stress formula is read, rather than supplied as a reduction.
        previous=json.loads(Path(cfg['a2_input']).read_text()); Sm=s.sympify(previous['parent_linear_stresses']['scalar_S'])
        sub={sym:s.Symbol(str(sym),positive=True) for sym in Sm.free_symbols}
        Sm=Sm.xreplace(sub)
        sg={s.Symbol('psi',positive=True):s.sqrt(average)*A,
            s.Symbol('psi_t',positive=True):freq*s.sqrt(average)*A,
            **{s.Symbol('psi_'+name,positive=True):-xx[i]*s.sqrt(average)*A/a**2 for i,name in enumerate(['x','y','z'])}}
        Sreal=Sm.subs(sg); Sf=Sreal.applyfunc(FTpoly)
        effective=s.simplify((Sf*qq)[2]/qq[2]/s.exp(-a*a*q2/4))
        P=s.simplify(effective.subs(dict.fromkeys(qq,0)))
        B=s.simplify(s.diff(effective,qq[2],2)/2)
        gaussian=s.exp(-R**2/(2*a*a))/((2*s.pi)**s.Rational(3,2)*a**3)
        lap=lambda value:s.diff(value,R,2)+2*s.diff(value,R)/R
        pair=s.factor(-(P*P*gaussian-2*P*B*lap(gaussian)+B*B*lap(lap(gaussian)))/(lam+2*mu))
        sources[label]={'S_Fourier':str(Sf),'longitudinal_P_plus_Bq2':str(effective),'P':str(P),'B':str(B),'pair_U_ell_zero_exact':str(pair)}
    out['scalar_finite_source']=sources
    # Generic k Hessian of the actual linearized parent, not a rotated spectrum target.
    kval=s.Matrix([s.Rational(1,1),s.Rational(2,1),s.Rational(4,1)])/s.sqrt(21)
    ua=s.Matrix(s.symbols('ux uy uz',real=True)); ta=s.Matrix(s.symbols('tx ty tz',real=True)); g=-ua*kval.T
    zeta=s.symbols('zeta'); F=s.eye(3)-zeta*g; ea=(s.eye(3)-F.T*F)/2
    V=s.diff(2*s.trace(ea)**2/2+s.trace(ea*ea),zeta,2).subs(zeta,0)/2
    curlu=-kval.cross(ua); V+=s.Rational(1,2)*kval.cross(ta).dot(kval.cross(ta))+s.Rational(3,4)*kval.dot(ta)**2+s.Rational(2,1)*(ta-curlu/2).dot(ta-curlu/2)
    Kg=s.hessian(V,list(ua)+list(ta)); eig=np.linalg.eigvalsh(np.array(Kg,dtype=float))
    data=json.loads(Path(cfg['a2_input']).read_text()); Kz=s.sympify(data['modes']['stiffness_matrix'])
    values={'k':1,'rho_el':1,'I_rot':1,'lambda_el':2,'mu_el':1,'kappa_c':4,'K_rot':1,'K_div_theta':1.5,'ell_lat':0}
    Kzn=np.array(Kz.subs({v:values[str(v)] for v in Kz.free_symbols}),dtype=float)
    out['generic_direction_modes']={'k_hat':str(kval),'generic_eigenvalues':eig.tolist(),'z_eigenvalues':np.linalg.eigvalsh(Kzn).tolist(),
      'maximum_difference':float(np.max(np.abs(eig-np.linalg.eigvalsh(Kzn))))}
    # Independent direct numerical parent evaluation of cubic/quartic coefficients.
    loops=json.loads(Path(cfg['loop_input']).read_text()); checks=[]
    val={'q':0.7,'nu':0.4,'external_nu':0.11,'external_k':0.09,'cos_angle':0.3,'c_psi':1.2,'c_gamma':0.8,'omega_psi':0.4,'p1':0.2,'p2':0.1}
    def number(expr):
        sym=s.sympify(expr)
        return complex(sym.subs({v:val[str(v)] for v in sym.free_symbols}).evalf())
    def direct(kind,pol,ex,inside,paired,plus,minus=0):
        q=val['q']; nu=val['nu']; w=val['external_nu']; kk=val['external_k']; z=val['cos_angle']; n=np.array([np.sqrt(1-z*z),0,z]); ez=np.array([0,0,1.])
        odd=plus-minus; even=plus+minus
        G=1j*q*np.outer(pol,ez)*odd; Ut=1j*nu*pol*odd
        Gz=-q*q*np.outer(pol,ez)*even; Utz=-nu*q*pol*even
        F=np.eye(3)-G; J=np.linalg.det(F); Fi=np.linalg.inv(F); C=Fi@Fi.T; EA=(np.eye(3)-F.T@F)/2
        B=F.T@F/J+val['p1']*np.trace(EA)*np.eye(3)+val['p2']*EA
        v=Fi@Ut; vg=np.outer(Fi@Utz+Fi@Gz@Fi@Ut,ez)
        pvec=kk*n; ivec=-pvec if paired else -pvec-q*ez; iw=-w if paired else -w-nu
        def lag(aa,bb):
            if kind=='psi':
                grad=1j*(pvec*aa+ivec*bb); ft=1j*(w*aa+iw*bb)
                return J*((ft+v@grad)**2+val['c_psi']**2*(grad@C@grad)+val['omega_psi']**2*(aa+bb)**2)/2
            W=ex*aa+inside*bb; ft=1j*(w*ex*aa+iw*inside*bb); grad=1j*(np.outer(ex,pvec)*aa+np.outer(inside,ivec)*bb)
            curl=1j*(np.cross(pvec,ex)*aa+np.cross(ivec,inside)*bb); lie=ft+grad@v+vg.T@W
            return J*(lie@C@lie)/2+val['c_gamma']**2*(curl@B@curl)/2
        return lag(1,1)-lag(1,0)-lag(0,1)
    for idx in range(3):
        pol=np.eye(3)[idx]; rec=loops['vertices'][idx]; z=val['cos_angle']; ex=np.array([z,0,-np.sqrt(1-z*z)])
        for kind in ['psi','W']:
            cv=number(rec['scalar_cubic']) if kind=='psi' else number(s.sympify(rec['W'][0]['cubic_vector'])[0])
            tv=number(rec['scalar_quartic']) if kind=='psi' else number(rec['W'][0]['quartic'])
            values=[]
            for delta in [0.001,0.0005]:
                cubic=(direct(kind,pol,ex,np.eye(3)[0],False,delta)-direct(kind,pol,ex,np.eye(3)[0],False,-delta))/(2*delta)
                quartic=(direct(kind,pol,ex,ex,True,delta,delta)-direct(kind,pol,ex,ex,True,delta,-delta)-direct(kind,pol,ex,ex,True,-delta,delta)+direct(kind,pol,ex,ex,True,-delta,-delta))/(4*delta**2)
                values.append({'delta':delta,'cubic':[cubic.real,cubic.imag],'quartic':[quartic.real,quartic.imag],'cubic_abs_error':abs(cubic-cv),'quartic_abs_error':abs(quartic-tv)})
            checks.append({'polarization':idx,'field':kind,'symbolic_cubic':[cv.real,cv.imag],'symbolic_quartic':[tv.real,tv.imag],'direct_parent_variations':values})
    out['loop_vertex_direct_parent_checks']=checks
    out['base_commit']=cfg['base_commit']; out['source_sha256']=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    def encode(o):
        if isinstance(o,s.Integer): return int(o)
        if isinstance(o,s.Rational): return str(o)
        raise TypeError(type(o).__name__)
    args.output.write_text(json.dumps(out,indent=2,default=encode)+'\n'); print(json.dumps(out,sort_keys=True,default=encode),flush=True)


if __name__=='__main__': main()
