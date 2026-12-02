#!/usr/bin/env python3
"""D1 continuation: canonical reduction, characteristics, weak exterior fields and rays."""
import argparse,json
from pathlib import Path
import numpy as np
import sympy as s
from scipy.integrate import quad, solve_ivp

def serial(v):
    if isinstance(v,s.MatrixBase):return serial(v.tolist())
    if isinstance(v,s.Basic):return str(v)
    if isinstance(v,dict):return {str(k):serial(x) for k,x in v.items()}
    if isinstance(v,(list,tuple)):return [serial(x) for x in v]
    if isinstance(v,np.generic):return v.item()
    return v

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--input',type=Path,required=True);ap.add_argument('--output',type=Path,required=True)
    args=ap.parse_args();cfg=json.loads(args.input.read_text());out={'base_commit':cfg['base_commit']}
    def emit(key,value):
        out[key]=serial(value);args.output.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out),flush=True)
    vec=lambda n:s.Matrix(s.symbols(n+'0:3',real=True))
    W,dtW,v,P=vec('W'),vec('dtW'),vec('v'),vec('Pi')
    dW=s.Matrix(3,3,lambda i,j:s.Symbol(f'W{i}d{j}',real=True))
    dv=s.Matrix(3,3,lambda i,j:s.Symbol(f'v{i}d{j}',real=True))
    dP=s.Matrix(3,3,lambda i,j:s.Symbol(f'Pi{i}d{j}',real=True))
    mu,eps=s.symbols('mu eps',positive=True)
    curl=s.Matrix([dW[2,1]-dW[1,2],dW[0,2]-dW[2,0],dW[1,0]-dW[0,1]])
    lie=dtW+dW*v+dv.T*W
    LW=mu*lie.dot(lie)/2-curl.dot(curl)/(2*eps)
    momentum=s.Matrix([s.diff(LW,x) for x in dtW])
    velocity=s.solve(list(momentum-P),list(dtW),dict=True)[0]
    H=s.expand((P.dot(dtW)-LW).subs(velocity))
    divergence=sum(dP[i,i]*W.dot(v)+P[i]*sum(dW[j,i]*v[j]+W[j]*dv[j,i] for j in range(3)) for i in range(3))
    target=P.dot(P)/(2*mu)+curl.dot(curl)/(2*eps)-v.dot(P.cross(curl))+s.trace(dP)*W.dot(v)-divergence
    emit('hamiltonian',{'parent':LW,'momentum':momentum,'solved_velocity':velocity,
        'Hamiltonian_raw':H,'local_identity_residual':s.simplify(H-target),
        'G_zero_integrated_H':P.dot(P)/(2*mu)+curl.dot(curl)/(2*eps)-v.dot(P.cross(curl)),
        'boundary_condition':'Reduction discards the displayed divergence only with periodic/decaying fields or its boundary flux explicitly retained. G=0 is the authorized invariant canonical subspace.'})
    omega,k,vel=s.symbols('omega k v_parallel',real=True)
    wt,pt=s.symbols('W_T Pi_T',real=True)
    # One transverse component for axial k, from the generated Hamiltonian.
    # P_T[v cross curl W] = -v_parallel d_z W_T.
    h_reduced=H.subs({**{a:0 for a in list(dv)+list(dW)+list(W)+list(P)+list(v)},
        P[0]:pt,W[0]:wt,v[2]:vel,dW[0,2]:s.Symbol('W_T_z')})
    hz=s.Symbol('W_T_z');qdot,pdot=s.symbols('W_T_t Pi_T_t')
    # Canonical EL: Wdot=H_P; Pdot=d_z H_Wz. Build its plane-wave matrix.
    eq1=qdot-s.diff(h_reduced,pt)
    hgrad=s.diff(h_reduced,hz)
    eq2=pdot-s.diff(hgrad,hz)*(s.I*k)**2*wt-s.diff(hgrad,pt)*s.I*k*pt
    e1=eq1.subs({qdot:-s.I*omega*wt,hz:s.I*k*wt})
    e2=eq2.subs(pdot,-s.I*omega*pt)
    pair=s.Matrix([[s.diff(eq,var) for var in [wt,pt]] for eq in [e1,e2]])
    r,cs,cp,Om=s.symbols('rho cs cp Omega',positive=True)
    g=lambda c:s.Matrix([[1,*list(v)],*[list([v[i]])+[v[i]*v[j]-(c*c if i==j else 0) for j in range(3)] for i in range(3)]])
    dr,phit=s.symbols('dr phi_t');grad=vec('phi_d')
    fluid2=-dr*(phit+v.dot(grad))-cs**2*dr**2/(2*r)-r*grad.dot(grad)/2
    eliminated=s.expand(fluid2.subs(dr,s.solve(s.diff(fluid2,dr),dr)[0]))
    acoustic=s.simplify(s.hessian(eliminated,[phit,*grad])*cs**2/r)
    psit=s.Symbol('psi_t');pg=vec('psi_d');psi=s.Symbol('psi')
    scalar=(psit+v.dot(pg))**2/2-cp**2*pg.dot(pg)/2-Om**2*psi**2/2
    scalar_metric=s.hessian(scalar,[psit,*pg])
    kval=s.symbols('k_rest');V=s.symbols('V',positive=True)
    rest_k_squared=s.solve(V**2*(cp**2*kval**2+Om**2)-cp**4*kval**2,kval**2)[0]
    rest_candidate=-s.sqrt(rest_k_squared)
    restfreq=s.simplify((V*kval+s.sqrt(cp**2*kval**2+Om**2)).subs(kval,rest_candidate))
    # Subsonic domain needed to simplify the square-root branch.
    restfreq=s.refine(restfreq,s.Q.positive(cp**2-V**2))
    group_res=s.simplify((V+cp**2*kval/s.sqrt(cp**2*kval**2+Om**2)).subs(kval,rest_candidate))
    emit('characteristics',{'canonical_transverse_H':h_reduced,'canonical_EL_matrix':pair,
        'canonical_characteristic_polynomial':s.factor(pair.det()),
        'Euclidean_uniform_transverse_denominator':s.simplify(pair.det().subs({omega:s.I*s.Symbol('nu'),vel:0})),
        'phonon_effective_quadratic_parent':eliminated,'g_ph_up_to_rho_over_cs_squared':acoustic,
        'g_psi_up_to_rhopsi':scalar_metric,'g_W_up_to_normalization':g(1/s.sqrt(mu*eps)),
        'W_polarizations':'Two identical transverse canonical pairs in locally frozen coefficients; flow gradients are lower derivative terms. No birefringence in the principal symbol.',
        'global_cone_conditions':'cs0=cgamma0=cpsi0 and (gamma_p-1)/2=-(n_mu+n_eps)/2=n_cpsi; kappa_Q=0 for an exact phonon metric.',
        'rest_k_parallel':rest_candidate,'rest_group_residual_subsonic':group_res,'rest_frequency_subsonic':restfreq,
        'rest_frequency_ratio':'omega_rest=omega_psi(rho)*sqrt(1-v^2/cpsi(rho)^2), held zero substrate group velocity; local WKB, subsonic.'})
    # Static equations are varied here from the fluid parent, retaining the source ensemble.
    rho0,c0,kappa,R,D,alpha=s.symbols('rho0 cs0 kappa_Q r D alpha_v',positive=True)
    f=s.Function('f')(R);density=s.Function('delta')(R)
    lf=-rho0*s.diff(f,R)**2/2+s.Symbol('sigma')*f
    el=s.diff(lf,f)-s.diff(R**2*s.diff(lf,s.diff(f,R)),R)/R**2
    C=s.symbols('C');trial=C/R
    Csol=s.solve(4*s.pi*R**2*rho0*s.diff(trial,R)+D,C)[0]
    phi=trial.subs(C,Csol);vr=s.diff(phi,R)
    vroot=-s.sqrt(2*alpha/R)
    sinkroot=s.simplify(-rho0*s.diff(R**2*vroot,R)/R**2)
    A=s.symbols('A',positive=True);nc,no,na=s.symbols('n_c n_omega n_a',real=True)
    delta0=-A/(2*c0**2*R**4)
    inverse_length=c0/s.sqrt(kappa)
    root_density=-alpha/c0**2*(1-s.exp(-inverse_length*R))/R
    radiallap=lambda expr:s.diff(R**2*s.diff(expr,R),R)/R**2
    root_check=s.simplify(c0**2*root_density-kappa*radiallap(root_density)+alpha/R)
    xi=s.symbols('xi',positive=True)
    D1,D2=s.symbols('D1 D2',real=True)
    source_cross=D1*phi.subs(D,D2)+D2*phi.subs(D,D1)
    on_shell_field_cross=s.simplify(source_cross/2)
    emit('static_flow',{'radial_static_EL':el,'point_flux_coefficient_from_EL':Csol,'point_potential':phi,'point_velocity':vr,
        'point_density_kappa_zero':delta0.subs(A,(D/(4*s.pi*rho0))**2),
        'density_operator':'(cs0^2-kappa_Q laplacian) delta=-v^2/2; delta=delta rho/rho0.',
        'pair_field_energy_cross':on_shell_field_cross,
        'pair_H_including_fixed_sink_source':s.simplify(on_shell_field_cross-source_cross),
        'pair_ensemble':'Fixed external sink strengths; on-shell Lpair=+D1D2/(4 pi rho0 R). The H includes -integral sigma phi. These sources have no derived particle inertia.',
        'root_flow_sink_density':sinkroot,'root_flow_density_kappa_zero':-alpha/(c0**2*R),
        'root_flow_density_kappa_positive_bounded_linear_solution':root_density,'root_density_operator_residual':root_check,
        'point_quantum_pressure_exterior':'delta=-A/(2 cs0^2 r^4)*(1+12 xi_Q^2/r^2+360 xi_Q^4/r^4+...) + C exp(-r/xi_Q)/r. The literal point-core convolution diverges; C is not fixed by weak exterior data.',
        'point_convolution_core_divergence_coefficient':'delta ~ -A exp(-r/xi_Q)/(2 kappa_Q r a_core) as a_core -> 0 in the formal linear equation; no physical core assigned.',
        'rest_clock_weak_general':-no*A/(2*c0**2*R**4)-A/(2*cp**2*R**4),
        'root_clock_weak':-no*alpha/(c0**2*R)-alpha/(cp**2*R)})
    core=[]
    for lower in cfg['formal_core_cutoffs']:
        rr=4.;kap=1.;aamp=0.001
        def fn(y):return (np.exp(-abs(rr-y))-np.exp(-(rr+y)))/y**3
        integ=quad(fn,lower,rr,epsabs=1e-12)[0]+quad(fn,rr,np.inf,epsabs=1e-12)[0]
        val=-aamp*integ/(4*kap*rr)
        core.append({'formal_lower_cutoff':lower,'r':rr,'delta':val,'lower_times_delta':lower*val})
    # First-order Fermat expansion from the characteristic equation, including anisotropic v.n term.
    speed,b,x=s.symbols('c_a b x',positive=True)
    rline=s.sqrt(x*x+b*b)
    rays={}
    for power in [1,4]:
        integrand=A/(2*speed**2)*((1+na*speed**2/c0**2)*rline**(-power)+x*x*rline**(-power-2))
        bending=s.simplify(s.integrate(-s.diff(integrand,b),(x,-s.oo,s.oo)))
        rays[str(power)]={'travel_time_even_perturbation_times_c':integrand,'bending':bending}
    emit('weak_ray_derivation',{'formal_core_diagnostic':core,'Fermat_expansion':'dt/dl=(1/c_a0)[1-v.n/c_a0+v^2/(2c_a0^2)+(v.n)^2/(2c_a0^2)-n_a delta]+O(v^3). The first-order irrotational term is an endpoint term.',
        'profiles':rays,'phonon_exponent':'(gamma_p-1)/2','optical_exponent':'n_c=-(n_mu+n_eps)/2',
        'point_profile_amplitude':'A=(D/(4 pi rho0))^2, power=4','root_profile_amplitude':'A=2 alpha_v, power=1',
        'ray_scope':'Acoustic characteristics use kappa_Q=0; optical ray comparisons here also use the self-consistent leading kappa_Q=0 Bernoulli shift. At positive kappa_Q the point-core density is not globally determined.'})
    records=[]
    for power in [1,4]:
      for n_a in cfg['ray_exponents']:
       for amp in cfg['ray_amplitudes']:
        for extent in cfg['ray_extents']:
         csn=1.;cn=1.;bval=1.;extent=float(extent)
         def medium(pos):
            radius=np.linalg.norm(pos);a=power/2+1
            vv=-np.sqrt(amp)*pos/radius**a
            jac=-np.sqrt(amp)*(np.eye(2)/radius**a-a*np.outer(pos,pos)/radius**(a+2))
            cc=cn*(1-n_a*amp/(2*csn**2*radius**power))
            gc=cn*n_a*amp*power/(2*csn**2)*pos/radius**(power+2)
            return vv,jac,cc,gc
         pos=np.array([-extent,bval]);vv,_,cc,_=medium(pos)
         direction=np.array([np.sqrt(1-(vv[1]/cc)**2),-vv[1]/cc]);momentum=direction/(cc+np.dot(vv,direction))
         def ode(t,y):
            vv,jac,cc,gc=medium(y[:2]);p=y[2:];pn=np.linalg.norm(p)
            return np.r_[vv+cc*p/pn,-jac.T@p-gc*pn]
         def end(t,y):return y[0]-extent
         end.terminal=True;end.direction=1
         sol=solve_ivp(ode,(0,3*extent),np.r_[pos,momentum],rtol=cfg['ray_rtol'],atol=cfg['ray_atol'],method='DOP853',events=end)
         final=sol.y[:,-1];group=ode(sol.t[-1],final)[:2]
         angle=-np.arctan2(group[1],group[0]);analytic=float(rays[str(power)]['bending'].subs({A:amp,speed:cn,na:n_a,c0:csn,b:bval}))
         energy=np.array([np.dot(medium(y[:2])[0],y[2:])+medium(y[:2])[2]*np.linalg.norm(y[2:]) for y in sol.y.T])
         records.append({'power':power,'n_a':n_a,'A':amp,'b':bval,'extent':extent,'angle':angle,'leading_analytic':analytic,'ratio':angle/analytic,
             'max_H_drift':float(np.max(abs(energy-energy[0]))),'endpoint_reached':bool(len(sol.t_events[0])),'steps':len(sol.t)})
    emit('ray_ODE',records)
    src=s.symbols('S0',real=True)
    response=rho0*src*s.exp(-inverse_length*R)/(4*s.pi*kappa*R)
    emit('static_backreaction',{'density_source_definition':'S_rho=S0 delta^3(x), with [S0]=L^5/T^2 in the Bernoulli equation.',
        'delta_rho_kappa_positive':response,'exterior_operator_residual':s.simplify(c0**2*response-kappa*radiallap(response)),
        'delta_rho_kappa_zero':'rho0 S0/cs0^2 delta^3(x): contact response, no exterior tail.',
        'general_continuity_current':'j_mat_i=a_i-d_j b_ij from the saved parent derivatives. Static rho0 laplacian delta_phi=div j_mat.',
        'point_current_potential':'j_mat=p delta^3(x) gives delta_phi=(p.r)/(4 pi rho0 r^3).',
        'spin_current':'j_mat=-(J cross grad delta^3)/2 has zero divergence: delta_phi=0 with decaying boundary conditions.',
        'curl_velocity':'v=grad phi has identically zero curl, including distributions with single-valued phi. No vortex/topological sector introduced.'})
    if not all(row['endpoint_reached'] and np.isfinite(row['angle']) and np.isfinite(row['max_H_drift']) for row in records):
        raise RuntimeError('Ray integration validity failed; raw observations emitted.')

if __name__=='__main__':main()
