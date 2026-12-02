#!/usr/bin/env python3
"""Parent Laplace operator, local heat-kernel variation, and induced metric Hessian."""
import argparse, hashlib, json
from pathlib import Path
import sympy as s


def main():
    ap=argparse.ArgumentParser(); ap.add_argument('--input',type=Path,required=True); ap.add_argument('--output',type=Path,required=True)
    args=ap.parse_args();cfg=json.loads(args.input.read_text());out={'base_commit':cfg['base_commit']}
    x=s.symbols('x0:4',real=True);K=s.symbols('K',real=True);tau,heat=s.symbols('tau heat',positive=True)
    xx=s.Matrix(x);r2=(xx.T*xx)[0];eye=s.eye(4)
    h=-K*(r2*eye-xx*xx.T)/3
    metric=eye+h; inverse=eye-h;volume=1+s.trace(h)/2
    truncate=lambda f:s.expand(f).coeff(K,0)+s.expand(f).coeff(K,1)*K
    # Conjugate the actual scalar Laplace-Beltrami operator to flat L2 measure.
    root=1+s.trace(h)/4; invroot=1-s.trace(h)/4; invvol=1-s.trace(h)/2
    gaussian=s.exp(-r2/(4*tau))
    applied=-root*invvol*sum(s.diff(truncate(volume*inverse[i,j])*s.diff(invroot*gaussian,x[j]),x[i]) for i in range(4) for j in range(4))
    perturb=s.expand(applied/gaussian).coeff(K,1)
    variance=2*tau*(heat-tau)/heat
    expectation=0
    for powers,coefficient in s.Poly(perturb,*x).terms():
        if any(p%2 for p in powers):continue
        expectation+=coefficient*s.prod(s.factorial2(p-1)*variance**(p//2) if p else 1 for p in powers)
    heat_response=s.simplify(-s.integrate(expectation,(tau,0,heat)))
    Gamma=[[[sum((s.diff(h[a,j],x[i])+s.diff(h[a,i],x[j])-s.diff(h[i,j],x[a]))/2 for a in [l]) for j in range(4)] for i in range(4)] for l in range(4)]
    Ricci=s.Matrix(4,4,lambda i,j:sum(s.diff(Gamma[a][i][j],x[a])-s.diff(Gamma[a][i][a],x[j]) for a in range(4)))
    R=s.trace(Ricci);a1=s.simplify(heat_response/(heat*R/K))
    out['heat_kernel']={'RNC_metric':str(metric),'flat_measure_operator_first_variation_divided_by_free_kernel':str(perturb),
      'bridge_variance':str(variance),'bridge_expectation':str(s.factor(expectation)),
      'heat_diagonal_response_per_K':str(heat_response),'curvature_from_Christoffels':str(R),'curvature_coefficient':str(a1)}
    # The determinant prescription fixes the additive vacuum convention explicitly.
    Lam,mu,hbar,c,N=s.symbols('Lambda mu hbar c N_s',positive=True)
    massless_vac=-N*hbar*c/(2*(4*s.pi)**2)*s.integrate(heat**-3,(heat,Lam**-2,s.oo))
    massless_R=-N*hbar*c/(2*(4*s.pi)**2)*a1*s.integrate(heat**-2,(heat,Lam**-2,s.oo))
    out['proper_time']={'definition':'W_E=-(hbar c/2) integral_{Lambda^-2}^infinity ds/s Tr(exp(-s D)); covariant scalar measure.',
      'vacuum_density_massless':str(massless_vac),'coefficient_R_massless':str(massless_R),
      'vacuum_density_massive':str(-N*hbar*c*mu**4*s.uppergamma(-2,mu**2/Lam**2)/(2*(4*s.pi)**2)),
      'coefficient_R_massive':str(-N*hbar*c*a1*mu**2*s.uppergamma(-1,mu**2/Lam**2)/(2*(4*s.pi)**2)),
      'induced_G_massless':str(s.simplify(c**4/(16*s.pi*(-massless_R)))),
      'vacuum_warning':'The determinant includes a cosmological density. Its metric Hessian is not a Fierz-Pauli graviton mass around a stationary flat vacuum unless the total vacuum stress is first zero.'}
    # Complete ten-component quadratic EH derivative form from actual Christoffels.
    labels=[(i,j) for i in range(4) for j in range(i,4)];hs=s.symbols(' '.join('h%d%d'%p for p in labels));hm=s.zeros(4)
    for (i,j),value in zip(labels,hs):hm[i,j]=hm[j,i]=value
    p=s.Matrix(s.symbols('p0:4',real=True))
    gam=[[[ (p[i]*hm[a,j]+p[j]*hm[a,i]-p[a]*hm[i,j])/2 for j in range(4)] for i in range(4)] for a in range(4)]
    # Euclidean integral sqrt(g)R, after integration by parts, GammaGamma form.
    gg=s.expand(sum(gam[a][i][b]*gam[b][i][a]-gam[a][i][i]*gam[b][a][b] for i in range(4) for a in range(4) for b in range(4)))
    pp=(p.T*p)[0];trace=s.trace(hm);div=hm*p
    invariants=[pp*s.trace(hm*hm),(div.T*div)[0],(p.T*hm*p)[0]*trace,pp*trace**2]
    coeffs=s.symbols('a1:5');poly=s.Poly(s.expand(gg-sum(a*b for a,b in zip(coeffs,invariants))),*(list(hs)+list(p)))
    fit=s.solve(poly.coeffs(),coeffs,dict=True)
    wave=s.symbols('omega_E k',real=True);gg_axis=gg.subs(dict(zip(p,[wave[0],0,0,wave[1]])))
    hessian=s.hessian(gg_axis,hs)
    gauge=s.Matrix([sum(p[i]*s.KroneckerDelta(j,a)+p[j]*s.KroneckerDelta(i,a) for a in [] ) for i,j in []]) if False else s.Matrix([[p[i]*s.KroneckerDelta(j,a)+p[j]*s.KroneckerDelta(i,a) for a in range(4)] for i,j in labels])
    gauge_axis=gauge.subs(dict(zip(p,[wave[0],0,0,wave[1]])))
    eps=s.symbols('eps');vol2=1+eps*trace/2+eps**2*(trace**2/8-s.trace(hm*hm)/4)
    out['quadratic_metric']={'components':[str(v) for v in hs],'invariant_basis':list(map(str,invariants)),
      'sqrt_g_R_GammaGamma':str(gg),'fitted_coefficients':{str(key):str(value) for key,value in fit[0].items()},
      'hessian_axis':[[str(value) for value in row] for row in hessian.tolist()],
      'linearized_gauge_kernel_residual':[[str(s.simplify(value)) for value in row] for row in (hessian*gauge_axis).tolist()],
      'cosmological_quadratic_density':str(s.expand(massless_vac*vol2).coeff(eps,2)),
      'covariant_two_derivative_operator':str(s.expand(massless_R*gg_axis)),
      'flat_equilibrium_requirement':'The unrenormalized induced vacuum density must be included in the four-form equilibrium equation; zero bare EH does not mean zero induced cosmological tadpole.'}
    out['source_sha256']=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    args.output.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,sort_keys=True),flush=True)


if __name__=='__main__':main()
