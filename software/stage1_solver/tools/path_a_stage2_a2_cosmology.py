"""Fixed-data expanding FLRW branches and brane-only exchange measurements."""
from pathlib import Path
import itertools
import json
import math
import sys

import numpy as np
from scipy.integrate import solve_ivp

CONFIG = Path(__file__).with_name("path_a_stage2_a2_config.json")
B = json.loads(CONFIG.read_text())["benchmark"]
RR, RM, AI, T_OBS = 1e24, 1e20, 1e-7, 1e4
Q0 = math.sqrt(3)
CLOCK = .5/math.sqrt(RR+RM)


def fluids(N, curvature):
    return RR*math.exp(-4*N), RM*math.exp(-3*N), curvature*math.exp(-2*N)/AI**2


def branch(name, delta, K=1., lam=0., curvature=0., f2=1., beta=0., mass=0.):
    scalar_q = name=="V1a-cons"
    scalar_phi = name=="V1b-written"
    dynamical = scalar_q or scalar_phi
    field0 = 0. if scalar_phi else Q0
    kinetic = f2 if scalar_phi else K
    def potential(field):
        if scalar_q:
            offset=(field-Q0)*(field+Q0)
            return delta-offset/2+lam*offset*offset/4,field*(-1+lam*offset)
        if scalar_phi:
            slope=-beta*Q0
            curv=f2*mass**2-beta**2
            return delta + field*(slope+curv*field/2),slope+curv*field
        return delta,0.

    def rates(u,y):
        N, hh, field, vel=y
        rad,dust,curv=fluids(N,curvature)
        scale=math.sqrt(rad+dust+curv+1)
        H=hh*scale
        pot,grad=potential(field)
        kin=kinetic*vel*vel/2
        # Spatial Einstein equation, with decaying propagation of the constraint residual.
        Hdot=-1.5*(H*H+rad/3+kin-pot)-curv/2
        scale_dot_over_scale=-H*(4*rad+3*dust+2*curv)/(2*scale**2)
        acc=-3*H*vel-grad/kinetic if dynamical else 0.
        dt_du=CLOCK*math.exp(u)
        return dt_du*np.array([H,Hdot/scale-hh*scale_dot_over_scale,vel,acc])

    def turnaround(u,y):
        return y[1]
    turnaround.terminal=True
    turnaround.direction=-1
    rad,dust,curv=fluids(0,curvature)
    y0=[0.,math.sqrt((rad+dust+delta-curv)/(rad+dust+curv+1)),field0,0.]
    umax=math.log1p(T_OBS/CLOCK)
    result=solve_ivp(rates,(0,umax),y0,method="LSODA",dense_output=True,events=turnaround,
                     rtol=2e-10,atol=[1e-11,1e-12,2e-12,2e-13])
    axis=np.linspace(0,result.t[-1],361)
    N,hh,field,vel=result.sol(axis)
    rad,dust,curv=np.array([fluids(n,curvature) for n in N]).T
    scale=np.sqrt(rad+dust+curv+1)
    H=hh*scale
    pot,grad=potential(field)
    kin=kinetic*vel**2/2
    rho=rad+dust+pot+kin
    pressure=rad/3+kin-pot
    denom=np.abs(rad)+np.abs(dust)+np.abs(pot)+np.abs(kin)+np.abs(curv)+1e-50
    t=CLOCK*np.expm1(axis)
    sane=np.abs(H)>1e-10*scale
    qp=np.full(len(t),np.nan)
    qp[sane]=(.5*(rho[sane]+3*pressure[sane]))/H[sane]**2
    we=np.divide(pressure,rho,out=np.full(len(t),np.nan),where=np.abs(rho)>1e-12*denom)
    # t=0 is the supplied initial hypersurface. Add the radiation-era age estimate for the power index.
    power=H*(t+CLOCK)
    def era(which):
        select=(which/denom>.9)&(qp>0)&(N>.1)
        return None if not np.any(select) else {"N_range":[float(N[select][0]),float(N[select][-1])],
                "median_w":float(np.median(we[select])),"median_qdec":float(np.median(qp[select])),
                "median_H_times_age":float(np.median(power[select]))}
    def numbers(x):
        return [float(i) if math.isfinite(i) else None for i in x]
    profile=dict(N=N.tolist(),time=t.tolist(),H=H.tolist(),field=field.tolist(),velocity=vel.tolist(),
                 radiation=rad.tolist(),matter=dust.tolist(),w_eff=numbers(we),q_dec=numbers(qp),
                 log_alpha_ratio_if_stretched=(3*N).tolist(),alpha_fractional_change_if_fixed=0.)
    return {"model":name,"delta":delta,"K":K if scalar_q else None,"lambda4":lam if scalar_q else None,
            "f2":f2 if scalar_phi else None,"beta":beta if scalar_phi else None,"m":mass if scalar_phi else None,
            "k_c":curvature,"event":"first_turnaround" if len(result.t_events[0]) else
            ("observer_endpoint" if result.success else "solver_failure"),"ode_message":result.message,
            "function_evaluations":result.nfev,"t_last":float(t[-1]),"H_last":float(H[-1]),
            "max_normalized_constraint_residual":float(np.max(np.abs(H**2+curv-rho)/denom)),
            "radiation_deceleration":era(rad),"matter_deceleration":era(dust),"profile":profile},result.success


def main(dest,sector):
    dest.touch(exist_ok=False)
    def emit(key,val):
        line=json.dumps({"object":key,"value":val},allow_nan=False)
        with dest.open("a") as out:
            out.write(line+"\n")
        print(line,flush=True)

    emit("preparation",dict(sector=sector,a0=AI,rho_rad0=RR,rho_mat0=RM,t_observe=T_OBS,
         time_coordinate="substrate t, c=6A=1",H0="expanding root of constraint for supplied densities",
         shared_inputs="No field value, velocity, chemical potential, fluid abundance or curvature reselected after shift",
         curvature_reference="k=1/16^2 at reference a=1 and fiducial H_time=1"))
    if sector=="common":
        cases=(("V1a-cons",dict(K=sgn*kk,lam=ll)) for sgn,kk,ll in
                itertools.product(B["kinetic_signs"],B["K_abs"],B["lambda4"]))
        cases=itertools.chain(cases,[("V1a-chemical_V2a-P=-rho",dict(curvature=0.)),
                                     ("V2a-P=-rho",dict(curvature=1./16**2))])
    elif sector=="written":
        mu=Q0-1
        cases=(("V1b-written",dict(f2=ff/6,beta=bb*mu,mass=mm)) for ff,bb,mm in
                itertools.product(B["f2_over_A"],B["beta_over_mu_initial"],B["m_phi"]))
    else:
        raise ValueError(sector)
    for label,params in cases:
        for delta in B["shifts"]:
            row,ok=branch(label,delta,**params)
            emit("branch",row)
            if not ok:
                raise RuntimeError(row["ode_message"])
    if sector=="common":
        for delta,gamma,sgn in itertools.product(B["shifts"],B["Gamma_freeze"],[-1,1]):
            # Time in units of the inverse absolute dimensionless feedback gain; no gravitational closure.
            t=np.array([0.,.001,.01,.1])
            out=solve_ivp(lambda t,v:-sgn*gamma*v,(0,.1),[delta],method="DOP853",t_eval=t,
                          rtol=2e-11,atol=1e-13)
            emit("V2b_brane_only",{"shift":delta,"Gamma":gamma,"gain_sign":sgn,"scaled_time":t.tolist(),
                 "rho_minus_target":out.y[0].tolist(),"linear_solution":(delta*np.exp(-sgn*gamma*t)).tolist()})
            if not out.success:
                raise RuntimeError(out.message)
        for rate in B["Gamma_q"]:
            # The identical fixed-q branch is integrated once above and shared analytically across rates.
            emit("V1a_chemical_rate",{"Gamma_q":rate,"qdot_initial":-rate*(Q0-Q0),
                 "relaxation_eigenvalue":-rate,"FLRW_trajectory":"V1a-chemical_V2a-P=-rho"})


if __name__=="__main__":
    main(Path(sys.argv[1]),sys.argv[2])
