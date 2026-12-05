"""Total Bianchi identity, rest-frame perturbations and expanding-background asymptotes."""
from pathlib import Path
import json
import sys
import sympy as s


def main(dest):
    dest.touch(exist_ok=False)
    def emit(name,rec):
        line=json.dumps({"object":name,"value":rec},default=str)
        with dest.open("a") as out: out.write(line+"\n")
        print(line,flush=True)
    H,A,K,v,gb,w,J,t=s.symbols("H A K v gamma w Q t")
    rr,dm,rv,rp,pv,k,a=s.symbols("rad dust rho_v rho_proj P_v k a")
    brane=J-3*H*(rv+pv); projected=-J-3*H*(1+w)*rp
    ray=k/a**2-(4*rr/3+dm+rv+pv+(1+w)*rp)/(4*A)
    dF=12*A*H*(ray-k/a**2)+4*H*rr+3*H*dm-brane-projected
    emit("Bianchi",{"drho_brane_vac":brane,"drho_proj":projected,
         "total_Einstein_constraint_derivative":s.factor(dF),
         "vac_plus_projection_derivative":s.factor(brane+projected),
         "w_minus_one_pure_vacuum":s.factor((brane+projected).subs({w:-1,pv:-rv})),
         "w_minus_one_scalar":s.factor((brane+projected).subs({w:-1,pv:K*v*v-rv}))})
    waveQ=-3*gb*H*K*v*v
    dr=brane.subs({J:waveQ,pv:K*v*v-rv}); dp=projected.subs({w:-1,J:waveQ})
    emit("damped_wave",{"Q":waveQ,"brane_energy_derivative":s.factor(dr),
        "bulk_w_minus_one":dp,"invariant_dot":s.factor(dp+gb/(1+gb)*dr),
        "initial_qddot_benchmark":s.sqrt(3)/K})
    R,gain,D=s.symbols("rate gain delta")
    kappa=R*gain
    vacc=D*s.exp(-kappa*t)
    emit("feedback",{"vacuum":vacc,"projected_pure_vacuum":D-vacc,
        "sum_derivative":s.diff(vacc+D-vacc,t),"bare_flux":s.diff(vacc,t),
        "convolution_integrand_in_comoving_energy":s.factor(-a**(3*(1+w))*s.diff(vacc,t))})
    # Mixed stress at an empty static projection. Linearize before setting the background to zero.
    e,drp,drv,vel,base,phi,psi,rate=s.symbols("e dr_proj dr_v vel rho_base Phi Psi rate")
    inv=s.diag(1-2*e*phi,-1-2*e*psi,-1-2*e*psi,-1-2*e*psi)
    u=s.Matrix([1-e*phi,e*vel,0,0])
    fluid=(1+w)*(base+e*drp)*(u*u.T)-w*(base+e*drp)*inv
    mix=fluid.diff(e).subs({e:0,base:0})
    flux=(-rate*(0+e*drv)*u).diff(e).subs(e,0)
    emit("empty_static_projection",{"delta_T_00_01_11":[mix[0,0],mix[0,1],mix[1,1]],
         "delta_Qnu_feedback":list(flux),"covariant_vacuum_spatial_equation":"partial_i delta rho_v = 0",
         "metric_forcing_coefficient":s.diff(mix[0,0],phi)})
    # Principal equations for a longitudinal mode on a rolling flat FLRW patch.
    # N,h expansion: H_loc=theta_proj/3, theta perturbation = div(velocity).
    ent,c2,kk,disp,dq,dpress=s.symbols("enthalpy c2 k2 div_velocity dq delta_rho_proj")
    # D_i q=0 fixes div_velocity = k^2 delta q/qdot. Momentum and energy
    # jointly require the fluid characteristic below when ent and w are nonzero.
    locked=kk*dq/v
    scalar_char=s.factor((-c2*kk+kk)*dq+gb*v*locked)
    fluid_char=s.factor(-ent*c2*kk*dq/v+w*(ent-gb*K*v*v)*locked)
    emit("wave_exchange_principal",{"delta_theta_from_alignment":locked,
         "scalar_characteristic":scalar_char,"projected_fluid_characteristic":fluid_char,
         "scalar_required_c2":s.solve(scalar_char,c2),"fluid_required_c2":s.solve(fluid_char,c2),
         "compatibility_polynomial":s.factor(fluid_char.subs(c2,1+gb)*v/(kk*dq)),
         "domain":"nonzero transfer, qdot, k, and finite longitudinal perturbation; gravity lower differential order"})
    emit("initial_fluid_principal",{"eigenvalues_at_nonzero_enthalpy":s.Matrix([[0,ent],[w/ent,0]]).eigenvals().__str__(),
         "projected_enthalpy":(1+w)*rp,"initial_enthalpy":((1+w)*rp).subs(rp,0)})


if __name__=="__main__":
    main(Path(sys.argv[1]))
