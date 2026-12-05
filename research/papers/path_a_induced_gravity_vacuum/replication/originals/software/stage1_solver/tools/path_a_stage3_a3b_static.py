"""Hydrostatic response on the inherited finite-radius source metrics, in the test-bath limit."""
import gzip
import json
import numpy as np
from scipy.integrate import cumulative_trapezoid,solve_ivp
from scipy.interpolate import CubicSpline
from path_a_stage3_a3b_common import SOURCE,DEFECT,Ledger,sha
out=Ledger("static")
with gzip.open(DEFECT) as f: saved=json.load(f)["rows"][0]
records=[json.loads(line) for line in SOURCE.open()]
out.emit("pins",source=sha(SOURCE),profile=sha(DEFECT),row=0,energy=saved["E_hat"],
         matching="rho_p(R) fixed; normalized by its value at the finite outer source radius; test-bath first variation")
for row in records:
    v=row["value"]
    if v.get("grid")!=513:continue
    r=np.asarray(v["r"]);phi=np.asarray(v["Phi"]);pot=CubicSpline(r,phi);R=r[-1]
    # Ratio = exp(-4 log(N/N_R)); integrate its log with independent boundary data.
    logratio=-2*(np.log1p(2*phi)-np.log1p(2*phi[-1]))
    ode=solve_ivp(lambda x,y:[-4*pot(x,1)/(1+2*pot(x))],(R,0),[0.],t_eval=r[::-1],
                  method="DOP853",rtol=2e-11,atol=1e-20,max_step=R/80)
    shifted=np.expm1(logratio);num=np.expm1(ode.y[0,::-1]);linear=-4*(phi-phi[-1])
    out.emit("source",source=row["object"],R=R,empty_exterior_gamma_minus_one=v["exterior_gamma_minus_one"],
             radiation_center_over_edge_minus_one=shifted[0],integrated_center=num[0],max_abs_ode_difference=max(abs(num-shifted)),
             max_abs_nonlinear_minus_linear=max(abs(shifted-linear)),max_abs_dust_force_per_density=max(abs(pot(r,1))),
             scalar_X0_exterior_gamma_minus_one=v["exterior_gamma_minus_one"],
             ghost_aligned_delta_rho_per_2XK_center_minus_edge=-(phi[0]-phi[-1]),
             ghost_unexcited_charge_delta_rho=0.,r=r[::10].tolist(),delta_rho_over_edge=shifted[::10].tolist())
    if not ode.success:raise ArithmeticError(ode.message)
