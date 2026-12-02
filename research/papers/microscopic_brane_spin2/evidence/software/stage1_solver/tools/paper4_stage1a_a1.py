#!/usr/bin/env python3
"""Symbolic jets of the fixed induced-metric A1 parent; no reduced input action."""
import argparse, hashlib, json
from pathlib import Path
import sympy as s


def main():
    ap=argparse.ArgumentParser(); ap.add_argument('--input',type=Path,required=True); ap.add_argument('--output',type=Path,required=True)
    args=ap.parse_args(); cfg=json.loads(args.input.read_text())
    cb,sigma,kappa,mu=s.symbols('c_b sigma_b kappa_K mu_psi',positive=True)
    p=s.Matrix(s.symbols('p_t p_x p_y p_z',real=True)); eta=s.diag(cb**2,-1,-1,-1)
    metric=eta-p*p.T; ei=eta.inv(); v=ei*p; b=s.symbols('inverse_coefficient')
    # Solve the inverse ansatz against the actual parent metric.
    ansatz=ei+b*v*v.T
    bsol=s.solve((metric*ansatz-s.eye(4))[0,0],b)[0]
    gi=ansatz.subs(b,bsol); D=s.factor(-metric.det(method='domain-ge')/cb**2)
    inverse_residual=(metric*gi-s.eye(4)).applyfunc(s.simplify)
    tension=-sigma*s.sqrt(D)
    h=s.Matrix(4,4,lambda i,j:s.Symbol('h_'+str(min(i,j))+str(max(i,j)),real=True))
    K=h/s.sqrt(D)
    bend=kappa*s.sqrt(D)*s.trace(gi*K*gi*K)/2
    vacuum=tension+bend
    tilt=s.symbols('s_tilt',real=True); background={p[0]:0,p[1]:0,p[2]:0,p[3]:tilt}
    H=tension.diff(p[0],p[0]) # force construction before matrix differentiation
    H=s.hessian(tension,list(p)).subs(background).applyfunc(s.simplify)
    covk=s.Matrix(s.symbols('omega k_x k_y k_z',real=True))
    q=s.factor((covk.T*gi.subs(background)*covk)[0])
    hplane=covk*covk.T
    bending_plane=s.factor(bend.subs(background).subs(dict(zip(h,hplane)), simultaneous=True))
    operator=s.factor((covk.T*H*covk)[0]+2*bending_plane)
    y=s.symbols('omega_squared')
    roots=s.solve(operator.subs(covk[0]**2,y),y)
    pole_slopes=[s.simplify(s.diff(operator.subs(covk[0]**2,y),y).subs(y,r)) for r in roots]
    # Metric variation of the actual scalar/Maxwell parent at a diagonal metric.
    zz=s.symbols('z'); a=s.Matrix(s.symbols('a_t a_x a_y a_z',real=True))
    psi=s.Symbol('psi',real=True); dpsi=s.Matrix(s.symbols('psi_t psi_x psi_y psi_z',real=True)); mu0=s.symbols('mu_0',positive=True)
    field=s.zeros(4)
    for i in range(4):
        for j in range(i+1,4):
            field[i,j]=s.Symbol(f'F_{i}{j}',real=True); field[j,i]=-field[i,j]
    # A metric direction is varied independently; this fixes the stress sign convention.
    gm=eta-zz*a*a.T
    gim=gm.inv(); volume=s.sqrt(-gm.det()/cb**2)
    scalar=(dpsi.T*gim*dpsi)[0]/2-mu**2*psi**2/2
    maxwell=-sum(gim[i,j]*gim[k,l]*field[i,k]*field[j,l] for i in range(4) for j in range(4) for k in range(4) for l in range(4))/(4*mu0)
    matter=volume*(scalar+maxwell)
    flat_coupling=s.factor(s.diff(matter,zz).subs(zz,0))
    # General tilt metric and its first/second embedding variations, from g itself.
    eps=s.Symbol('eps'); tilted_metric=metric.subs(dict(zip(p,s.Matrix([0,0,0,tilt])+eps*a)), simultaneous=True)
    dg=tilted_metric.diff(eps).subs(eps,0); ddg=tilted_metric.diff(eps,2).subs(eps,0)/2
    # Actual metric -> connection -> Riemann in spherical coordinates.
    t,r,th,ph=s.symbols('t r vartheta varphi',real=True); alpha=s.symbols('alpha_t',real=True); f=s.Function('f')(r)
    coords=[t,r,th,ph]; w=alpha*t+f
    base=s.diag(cb**2,-1,-r**2,-r**2*s.sin(th)**2); dw=s.Matrix([s.diff(w,x) for x in coords])
    gr=base-dw*dw.T; gri=gr.inv().applyfunc(s.simplify)
    conn={}
    for i in range(4):
        for j in range(4):
            for k in range(4):
                conn[i,j,k]=s.simplify(sum(gri[i,l]*(s.diff(gr[l,k],coords[j])+s.diff(gr[l,j],coords[k])-s.diff(gr[j,k],coords[l])) for l in range(4))/2)
    def riemann(a,b,c,d):
        return s.simplify(sum(gr[a,e]*(s.diff(conn[e,b,d],coords[c])-s.diff(conn[e,b,c],coords[d])+sum(conn[e,l,c]*conn[l,b,d]-conn[e,l,d]*conn[l,b,c] for l in range(4))) for e in range(4)))
    curv={str(ix):str(riemann(*ix)) for ix in [(0,1,0,1),(0,2,0,2),(0,2,1,2),(1,2,1,2),(1,3,1,3),(2,3,2,3)]}
    flatjets={**dict.fromkeys(p,0),**dict.fromkeys(h,0)}
    firstjets=[s.simplify(s.diff(vacuum,x).subs(flatjets)) for x in list(p)+list(set(h))]
    out={
      'base_commit':cfg['base_commit'],'parent_D':str(D),'parent_metric':str(metric),
      'inverse_residual':str(inverse_residual),'vacuum_parent':str(vacuum),
      'tilt_tension_hessian':str(H),'tilt_q':str(q),'tilt_bending_plane_coefficient':str(bending_plane),
      'tilt_fourier_operator':str(operator),'omega_squared_roots':[str(x) for x in roots],
      'pole_slopes_d_operator_d_omega2':[str(x) for x in pole_slopes],
      'kappa_zero_operator':str(operator.subs(kappa,0)),
      'flat_matter_w_squared_coefficient':str(flat_coupling),
      'tilt_metric_linear_variation':str(dg),'tilt_metric_quadratic_coefficient':str(ddg),
      'stationary_metric':str(gr),'stationary_curvature_covariant':curv,
      'static_metric':str(gr.subs(alpha,0)),
      'static_curvature_covariant':{k:str(s.sympify(v).subs(alpha,0)) for k,v in curv.items()},
      'vacuum_parent_first_jet_derivatives_at_zero':[str(x) for x in firstjets],
      'vacuum_EL_convention':'-partial_mu(dL/dw_mu)+partial_mu partial_nu(dL/dw_munu), with symmetric second jets',
      'vacuum_tension_current':str(s.Matrix([s.diff(tension,x) for x in p])),
      'sympy':s.__version__,'source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    }
    args.output.write_text(json.dumps(out,indent=2)+'\n'); print(json.dumps(out,sort_keys=True),flush=True)


if __name__=='__main__': main()
