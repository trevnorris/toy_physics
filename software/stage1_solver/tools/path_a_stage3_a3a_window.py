"""Uniform Euclidean exclusions inherited from both A1 integrand sign proofs."""
import json
import sympy as s
from path_a_stage3_a3a_common import Ledger,DATA,sha
out=Ledger("window_sympy")
a,b,N,S,X=s.symbols("w_grav w_comp N_scalar g_scalar g_composite")
pin=DATA.parent/"path_a_stage1_a1_data/euclidean_monotonicity.json"
earlier=json.loads(pin.read_text());out.emit("heat_decomposition",difference=s.expand(a*N*S+b*X-(b*(N*S+X)+(a-b)*N*S)),A1hash=sha(pin),model_signs={k:earlier[k+"_monotonicity"]["g_signs_zero_positive"][0] for k in ["Pop-S0_m0_FW","Pop-S0_m0_FR","Pop-Mix2_FW","Pop-Mix2_FR","Pop-PathB_FR","Pop-Mix1_FR"]})
r,t=s.symbols("r t",positive=True)
for n in (2,3):
    out.emit("window_derivative",n=n,dr=s.factor(s.diff((1-s.exp(-r*r*t))**n,r)),ratio_domain="0<r<=1")
A=s.symbols("A",nonzero=True);d2,d0=2/A,-1/A
out.emit("Newton_limits",Phi=s.factor(A*(2*d2+d0)/3),Psi=s.factor(A*(d2-d0)/3))
