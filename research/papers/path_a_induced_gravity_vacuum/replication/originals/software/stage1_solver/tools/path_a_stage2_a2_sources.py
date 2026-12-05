"""Isolated weak-field radial boundary value problem in the E2 Einstein regime."""
from pathlib import Path
import gzip
import hashlib
import json
import sys

import numpy as np
from scipy.integrate import simpson, solve_bvp
from scipy.interpolate import CubicHermiteSpline
from scipy.special import erf

ROOT = Path(__file__).resolve().parents[3]
PROFILE = ROOT / "research/pde_ledger_v3/_measurements/path_b_stage1_b1_data/neutral_up.json.gz"
G = 1/(16*np.pi*(1/6))
SCALE = 1e-8


def main(dest):
    dest.touch(exist_ok=False)
    def emit(name, payload):
        line=json.dumps({"object":name,"value":payload},allow_nan=False)
        with dest.open("a") as out:
            out.write(line+"\n")
        print(line,flush=True)

    with gzip.open(PROFILE) as handle:
        source = json.load(handle)["rows"][0]
    emit("source_provenance",{"input":str(PROFILE.relative_to(ROOT)),
         "sha256":hashlib.sha256(PROFILE.read_bytes()).hexdigest(),"row":0,
         "wp":source["wp"],"wm":source["wm"],"E_over_Q_hat":source["E_over_Q_hat"],
         "saved_energy":source["E_hat"],"weak_field_density_unit":SCALE,"G":G})
    grid = np.array(source["r"])
    fields = np.array(source["y"])
    interp = CubicHermiteSpline(grid,fields[::2].T,fields[1::2].T,axis=0)

    def defect(r):
        u,fp,fm,pot = interp(r).T
        du,dp,dm,de = interp(r,1).T
        grad = du**2/2+dp**2+dm**2
        energy = (u*u-1)**2/(8*source["eta"]**2)+u*u*(fp**2+fm**2)
        kinetic = (source["wp"]-pot)**2*fp**2+(source["wm"]+pot)**2*fm**2
        electric = de**2/(2*source["alpha"])
        rho = grad+energy+kinetic+electric
        pr = grad-energy+kinetic-electric
        pt = -grad-energy+kinetic+electric
        return rho,pr,pt

    radius_g = 8.
    norm = erf(radius_g/np.sqrt(2))-np.sqrt(2/np.pi)*radius_g*np.exp(-radius_g**2/2)
    def gaussian(r):
        return (np.exp(-r*r/2)/(norm*(2*np.pi)**1.5),np.zeros_like(r),np.zeros_like(r))

    for name,R,stress in [("truncated_gaussian",radius_g,gaussian),("bound_neutral",grid[-1],defect)]:
        for n,rtol in [(257,1e-7),(513,1e-9)]:
            mesh=np.linspace(0,R,n)
            def rhs(r,y):
                rho,pr,pt=stress(r)
                return np.array([y[1],4*np.pi*G*(rho+pr+2*pt),y[3],4*np.pi*G*rho])
            def bc(left,right):
                return [left[1],left[3],right[0]+R*right[1],right[2]+R*right[3]]
            sol=solve_bvp(rhs,bc,mesh,np.zeros((4,n)),S=np.diag([0,-2,0,-2]),
                          tol=rtol,max_nodes=40000)
            r=np.linspace(0,R,401)
            rho,pr,pt=stress(r)
            field=sol.sol(r)
            fine=np.linspace(0,R,8193)
            en,rad,tan=stress(fine)
            total=simpson(4*np.pi*fine**2*en,x=fine)
            trace=simpson(4*np.pi*fine**2*(rad+2*tan),x=fine)
            phi,dphi,psi,dpsi=field
            gamma=psi/phi
            ext_gamma=gamma[-1]
            row={"radius":R,"grid":n,"bvp_status":sol.status,"message":sol.message,
                 "nodes":len(sol.x),"max_bvp_residual":float(max(sol.rms_residuals)),
                 "E_scaled":SCALE*total,"spatial_trace_scaled":SCALE*trace,
                 "r":r.tolist(),"T00":(SCALE*rho).tolist(),"P_radial":(SCALE*pr).tolist(),
                 "P_tangent":(SCALE*pt).tolist(),"Phi":(SCALE*phi).tolist(),
                 "Psi":(SCALE*psi).tolist(),"gamma":gamma.tolist(),
                 "G_eff_force_over_G_using_total_mass":(r*r*dphi/(G*total)).tolist(),
                 "exterior_gamma_minus_one":ext_gamma-1,
                 "exterior_Geff_over_G":R*R*dphi[-1]/(G*total),
                 "cassini_absolute_benchmark":2.3e-5,
                 "exterior_radius_2R_probe":{"r":2*R,"Phi":SCALE*phi[-1]/2,
                    "Psi":SCALE*psi[-1]/2,"G_eff":R**2*dphi[-1]/total,"gamma":ext_gamma}}
            if name=="truncated_gaussian":
                base=np.empty_like(r)
                base[0]=np.sqrt(2/np.pi)
                base[1:]=erf(r[1:]/np.sqrt(2))/r[1:]
                exact=-G*(base-np.sqrt(2/np.pi)*np.exp(-R**2/2))/norm
                row["maximum_relative_analytic_error"]=float(max(abs(phi/exact-1)))
            emit(name,row)
            if not sol.success:
                raise RuntimeError(sol.message)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
