"""Finite-spacing saddle, response cross-checks, and resolution summary for M1b.1."""
import csv
import json
import math
from pathlib import Path
import subprocess
import tempfile
import numpy as np
from scipy.linalg import solve_banded

data=Path("research/pde_ledger_v3/_measurements/model_m_stage1b_pilot_data")
def read(name):
    with (data/name).open() as f: return list(csv.DictReader(f))
def write(name,rows):
    with (data/name).open("w") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def wall(e,r,R):
    h=1/r;k=math.sqrt(1+e/4)
    x=np.arange(R*r+1)*h
    u=2*np.pi-4*np.arctan(math.sqrt(e/(4+e))*np.sinh(k*x))
    def residual(v): return (2*v[1:-1]-v[2:]-v[:-2])*r*r+np.sin(v[1:-1])+e/2*np.sin(v[1:-1]/2)
    sample=np.max(np.abs(residual(u)))
    u[-1]=0
    for step in range(40):
        res=residual(u)
        if np.max(np.abs(res))<4e-13: break
        diag=2*r*r+np.cos(u[1:-1])+e/4*np.cos(u[1:-1]/2)
        matrix=np.zeros((3,len(diag)))
        matrix[0,1:]=-r*r; matrix[1]=diag; matrix[2,:-1]=-r*r
        update=solve_banded((1,1),matrix,-res)
        u[1:-1]+=update
    err=np.max(np.abs(residual(u)))
    if err>=4e-13: raise ArithmeticError("tree wall residual")
    prof=np.asarray(u)
    face=2*np.interp(np.pi/2,prof[::-1],x[::-1])
    return dict(eps=e,r=r,R=R,eta=0,sampled_continuum_residual=sample,
                discrete_saddle_residual=err,width_by_linear_interpolation=face,
                lattice_tail=2*r*math.asinh(k/(2*r)),continuum_tail=k)
def main():
    with tempfile.TemporaryDirectory() as tmp:
        exe=Path(tmp)/"response"
        source=Path(__file__).with_name("model_m_stage1b_pilot_response.cpp")
        subprocess.run(["g++","-O3","-std=c++17",str(source),"-o",str(exe)],check=True)
        with (data/"wilson_response.csv").open("w") as f: subprocess.run([str(exe)],stdout=f,check=True)
    walls=[wall(e,r,R) for e in [1e-6,1e-4,.01,.1,.5,3.5,3.9,4.5] for r in [5,10] for R in [32,44]]
    write("tree_walls.csv",walls)
    wilson=read("wilson_pressure.csv")
    details=[]
    for m1 in [.1,.2,.4]:
        rows=[r for r in wilson if float(r["m1"])==m1 and float(r["m0"])==0]
        a,b=rows[-2:]
        details.append(dict(m1=m1,**{key:float(b[key]) for key in ["pressure_in_minus_out","beta_in","beta_out"]},
             **{key+"_spread":abs(float(a[key])-float(b[key])) for key in ["pressure_in_minus_out","beta_in","beta_out"]}))
    resp=read("wilson_response.csv")
    checks=[]
    for m in [-.2,-.1,.1,.2]:
        points=[r for r in resp if float(r["mass"])==m and int(r["nodes"])==32]
        coarse=[r for r in resp if float(r["mass"])==m and int(r["nodes"])==16]
        ref=next(float(r["beta"]) for r in read("wilson_bz.csv") if float(r["mass"])==m and int(r["nodes"])==56)
        def extrapolate(rr):
            return (4*float(rr[-1]["beta_subtracted"])-float(rr[-2]["beta_subtracted"]))/3
        checks.append(dict(m=m,ward_residual_fine=float(points[0]["bubble"])-float(points[0]["contact"]),
                      ward_residual_coarse=float(coarse[0]["bubble"])-float(coarse[0]["contact"]),
                      extrapolated=extrapolate(points),difference_to_primary=extrapolate(points)-ref,
                      cross_refinement=abs(extrapolate(points)-extrapolate(coarse))))
    screen=read("homogeneous_screen.csv")
    scenarios=[]
    for term in ["A_one_loop","B_flat_large_N_diff"]:
        vals=[]
        for rr in screen:
            if rr["sector"]!=term: continue
            bi=float(rr["beta_z_in"])+float(rr["beta_psi_in"])
            bo=float(rr["beta_z_out"])+float(rr["beta_psi_out"])
            vals.append((bi-bo)/(2*bo))
        scenarios.append(dict(sector=term,min_rc_over_HW=min(vals),max_rc_over_HW=max(vals)))
    # Only homogeneous matching is applied. No profile or localization is inferred from these ratios.
    pivot=[r for r in screen if int(r["N"])==100 and float(r["gtheta"])==1e-3 and int(r["cutoff"])==5
           and float(r["m1"])==.1 and float(r["m0"])==0 and
           ((r["sector"]=="A_one_loop" and float(r["in_parameter"])==.1 and float(r["out_parameter"])==2 and r["lambda_z"]=="0")
           or (r["sector"]=="B_flat_large_N_diff" and float(r["in_parameter"])==.8 and float(r["out_parameter"])==.01))]
    (data/"screen_summary.json").write_text(json.dumps(dict(wilson=details,crosschecks=checks,
        homogeneous_rows=len(screen),dgp=scenarios,illustrative_rows=pivot),indent=2)+"\n")
    print("pressure",details,"Bessel Wilson crosschecks",checks,"local crossover",scenarios)
if __name__=="__main__": main()
