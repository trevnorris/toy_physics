#!/usr/bin/env python3
"""B1 units, four-form variation, and bare scalar-QED vertices/gauge variation."""
import argparse,hashlib,json
from pathlib import Path
import sympy as s
from sympy.calculus.euler import euler_equations


def main():
    ap=argparse.ArgumentParser(); ap.add_argument('--input',type=Path,required=True); ap.add_argument('--output',type=Path,required=True)
    args=ap.parse_args(); cfg=json.loads(args.input.read_text()); out={'base_commit':cfg['base_commit']}
    units={name:s.Matrix(v) for name,v in cfg['dimensions'].items()}; ED=s.Matrix([1,-1,-2,0]); rows=[]
    for name,factors,target in cfg['dimension_terms']:
        value=sum((s.Rational(power)*units[key] for key,power in factors.items()),s.zeros(4,1))
        rows.append({'term':name,'dimension':list(map(str,value)),'residual':list(map(str,value-(ED if target=='ED' else s.zeros(4,1))))})
    out['dimensions']={'basis':['M','L','T','Q'],'terms':rows,'registry':cfg['dimensions']}
    coords=s.symbols('x0 x y z',real=True); volume=s.Function('volume')(*coords)
    C={ix:s.Function('C'+''.join(map(str,ix)))(*coords) for ix in [(0,1,2),(0,1,3),(0,2,3),(1,2,3)]}
    def component(indices):
        if len(set(indices))<3:return s.Integer(0)
        inversions=sum(indices[i]>indices[j] for i in range(3) for j in range(i+1,3))
        return (-1)**inversions*C[tuple(sorted(indices))]
    def F4(indices):
        return sum((-1)**i*s.diff(component(indices[:i]+indices[i+1:]),coords[indices[i]]) for i in range(4))
    qfield=s.simplify(-sum(s.LeviCivita(i,j,k,l)*F4((i,j,k,l)) for i in range(4) for j in range(4) for k in range(4) for l in range(4))/(24*volume))
    energy=s.Function('epsilon'); LV=-volume*energy(qfield)
    cel=[eq.lhs for eq in euler_equations(LV,list(C.values()),coords)]
    time_hessian=s.hessian(LV,[s.diff(v,coords[0]) for v in C.values()])
    # Generic epsilon'' is a jet coordinate for rank, not a callable numeric function.
    epsilon_second=s.symbols('epsilon_second',nonzero=True)
    derivative_atoms=time_hessian.atoms(s.Subs)
    hessian_generic=time_hessian.xreplace({atom:epsilon_second for atom in derivative_atoms})
    hessian_degenerate=hessian_generic.subs(epsilon_second,0)
    # Metric inverse varied through its actual determinant at fixed four-form flux.
    a=s.symbols('g00inv g11minusinv g22minusinv g33minusinv',positive=True); flux,q=s.symbols('flux q',real=True)
    gi=s.diag(a[0],-a[1],-a[2],-a[3]); V=s.sqrt(-1/gi.det()); qmetric=-flux/V; Lmetric=-V*energy(qmetric)
    T00=s.simplify(2*s.diff(Lmetric,a[0])/V)
    rho=s.simplify((a[0]*T00).subs(flux,-q*V))
    ev,kq,qm,shift,chem=s.symbols('epsilon_vac0 chi_q_inverse q_min Delta_epsilon_loop mu_q',real=True)
    benchmark=ev+kq*(q-qm)**2/2; grav=s.simplify(benchmark-q*s.diff(benchmark,q)); roots=s.solve(grav,q)
    shifted=s.solve(grav+shift,q); fixedchem=s.solve(s.diff(benchmark,q)-chem,q)[0]
    out['four_form']={'q_from_C':str(qfield),'C_EL':list(map(str,cel)),'time_hessian':str(time_hessian),'time_hessian_rank':hessian_generic.rank(),
      'rank_jet_substitution':{str(atom):str(epsilon_second) for atom in derivative_atoms},'hessian_generic':str(hessian_generic),'hessian_degenerate':str(hessian_degenerate),'rank_degenerate':hessian_degenerate.rank(),
      'T00_from_metric_variation':str(T00),'rho_grav':str(rho),'benchmark_rho_grav':str(grav),'equilibrium_roots':list(map(str,roots)),
      'shifted_equilibrium_roots':list(map(str,shifted)),'epsilon_second_derivative':str(s.diff(benchmark,q,2)),
      'q_at_fixed_chemical_constant':str(fixedchem),'change_in_rho_at_fixed_chemical_constant':str(s.simplify((grav+shift).subs(q,fixedchem)-grav.subs(q,fixedchem))),
      'matter_addition':'No C-dependent matter coupling is present; the C Euler equation remains the emitted equation. Constant-q stress is proportional to g_mu_nu.'}
    # Actual gauge-covariant derivatives, including the complete spatial D^2 operator.
    ph=s.Function('Phi')(*coords); pb=s.Function('Phi_bar')(*coords); aa=[s.Function('A'+str(i))(*coords) for i in range(4)]
    gauge=s.Function('lambda_gauge')(*coords); charge,alpha,cut,m=s.symbols('g_charge alpha_Phi Lambda mu_Phi',real=True)
    D=lambda field,index,sign,potential: s.diff(field,coords[index])+sign*s.I*charge*potential[index]*field
    lap=lambda field,sign,potential:sum(D(D(field,i,sign,potential),i,sign,potential) for i in range(1,4))
    d2=lap(ph,1,aa); d2b=lap(pb,-1,aa)
    Lscalar=sum(D(pb,i,-1,aa)*D(ph,i,1,aa) for i in range(4))+m*m*pb*ph+alpha*d2b*d2/cut**2
    cubic=s.expand(s.diff(Lscalar,charge).subs(charge,0)); quartic=s.expand(s.diff(Lscalar,charge,2).subs(charge,0)/2)
    phase=s.exp(-s.I*charge*gauge); transformed=[aa[i]+s.diff(gauge,coords[i]) for i in range(4)]
    cov_residual=[s.simplify(s.expand(D(phase*ph,i,1,transformed)/phase-D(ph,i,1,aa))) for i in range(4)]
    lap_residual=s.simplify(s.expand(lap(phase*ph,1,transformed)/phase-d2))
    f_residual=[s.simplify(s.diff(transformed[j],coords[i])-s.diff(transformed[i],coords[j])-s.diff(aa[j],coords[i])+s.diff(aa[i],coords[j])) for i in range(4) for j in range(i+1,4)]
    out['sqed_parent']={'Euclidean_scalar_parent':str(Lscalar),'D_spatial_squared':str(s.expand(d2)),
      'cubic_coefficient_of_g_charge':str(cubic),'quartic_coefficient_of_g_charge_squared':str(quartic),
      'covariant_derivative_gauge_residuals':list(map(str,cov_residual)),'spatial_D2_gauge_residual':str(lap_residual),'F_gauge_residuals':list(map(str,f_residual)),
      'higher_charge_orders':[str(n) for n in range(5) if s.diff(Lscalar,charge,n).subs(charge,0)!=0],
      'normalization':'g_charge=e_ch/hbar in SI. Canonical loop units later use e_eff^2=4 pi alpha_QED; c=Lambda=hbar=1.'}
    out['source_sha256']=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(); out['sympy']=s.__version__
    args.output.write_text(json.dumps(out,indent=2)+'\n'); print(json.dumps(out,sort_keys=True),flush=True)


if __name__=='__main__':main()
