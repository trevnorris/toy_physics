"""Finite-cutoff geometry and local-pressure diagnostics at the first stop."""
import json
import math
from pathlib import Path

import mpmath as mp
import numpy as np

data=Path("research/pde_ledger_v3/_measurements/model_m_stage1_m1_data")
records=json.loads((data/"classical_geometry.json").read_text())
# Open links give the path-graph Laplacian. A fixed wall position is essential
# for a shape derivative, so keep the background grid fixed during each test.
def layers(width,offset):
    return [j for j in range(-math.ceil(width),math.ceil(width)+1)
            if -width/2 < j+offset < width/2]

def graph(n):
    grad=np.diff(np.eye(n),axis=0)
    return grad.T@grad

def probe(n):
    # Derivative of the complex Gaussian determinant wrt its positive diagonal
    # at one parallel momentum. Only an operator witness, no saddle assumption.
    b=graph(n)+np.eye(n)
    return np.linalg.slogdet(b)[1],np.trace(np.linalg.solve(b,np.eye(n)))

counts=[]
for r in records:
    for cutoff in [5,10]:
        H=r["H_over_ell0"]*cutoff
        counts.append(dict(epsilon=r["epsilon"],theta_b_over_pi=r["theta_b_over_pi"],
                           cutoff=cutoff,H_in_sites=H,counts=[len(layers(H,o)) for o in [0,0.5]],
                           distance_to_integer=abs(H-round(H))))
sample=next(r for r in counts if r["epsilon"]==0.5 and r["theta_b_over_pi"]==0.5 and r["cutoff"]==5)
example=[]
for delta in [-0.01,0.,0.01]:
    H=sample["H_in_sites"]+delta
    for offset in [0,0.5]:
        n=len(layers(H,offset))
        det,trace=probe(n)
        example.append(dict(H=H,offset=offset,n=n,logdet=det,trace_inverse=trace))
# Refinement of the diagnostic in a continuum Neumann slab with a constant
# trial mass zero: subtract both infinite-volume and isolated-face terms in
# this diagnostic only. Each round trip weighs exp(-2 p H).
mp.mp.dps=45
A=mp.quad(lambda p:p**3*mp.log(-mp.expm1(-2*p)),[0,1,mp.inf])/(8*mp.pi**2)
# Dimensionless size of an additive shift per unit log(weight) per active
# lattice site. Tabulated as a sensitivity, not applied to the action.
pressure=[dict(g_theta=g,cutoff=cutoff,abs_dP_over_V0_dlogC=g*cutoff**5)
          for g in [1e-6,1e-3,1e-1] for cutoff in [5,10]]
report=dict(registrations_in_spacing=[0,0.5],grid=counts,example=example,
            normalization_susceptibility=pressure,
            trial_Neumann_complex_scalar_residual_H4_over_hbarc=mp.nstr(A,30),
            trial_quadrature_minus_series=mp.nstr(A+3*mp.zeta(5)/(64*mp.pi**2),4))
(data/"face_cutoff.json").write_text(json.dumps(report,indent=2)+"\n")
print("widths",len(counts),"different layer counts",sum(x["counts"][0]!=x["counts"][1] for x in counts))
print("absolute pressure susceptibility",pressure)
print("shape witness",example)
