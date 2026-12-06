"""Exact homogeneous and graph identities. The wall test uses the lattice action."""
import itertools
import json
from pathlib import Path
import sympy as s

out=Path("research/pde_ledger_v3/_measurements/model_m_stage1b_pilot_data/sympy.json")
M,L,T,Q=s.symbols("M L T Q",positive=True)
hbar=M*L**2/T
speed=L/T
eng=M*L**2/T**2
dens=eng/L**4
K=dens*L**2
a=L
si=[
 ("site weight from material energy density",dens*a**5/(hbar*speed),1),
 ("lattice wall bond coefficient",K*a**3/(hbar*speed),1),
 ("phase-gradient energy per spatial four-volume",K/a**2,M/(L**2*T**2)),
 ("conversion from free energy per Euclidean cell",hbar*speed/a**5,M/(L**2*T**2)),
 ("domain wall excess per brane volume",hbar*speed/a**4,M/(L*T**2)),
 ("wall curvature from homogeneous susceptibility",dens/K,1/L**2),
 ("Dirac hop energy",hbar*speed/a,eng),
 ("scalar mass insertion in difference operator",a**2*dens/K,1),
 ("link phase from SI vector potential",Q*(M*L/(T*Q))*a/hbar,1),
 ("elementary magnetic flux from a plaquette phase",hbar/Q,M*L**2/(T*Q)),
 ("five-dimensional continuum gauge stiffness",a**4*dens/(hbar*speed),1/L),
 ("thermal free energy to normal pressure",eng/L**3/a,M/(L**2*T**2))]
results={"engine":s.__version__,"si":[[name,str(v),str(ref),
    [int(s.expand_power_base(v/ref).as_powers_dict().get(j,0)) for j in (M,L,T,Q)]]
    for name,v,ref in si]}
def export(key,v): results[key]=str(v)
C,n,Zw,Zr=s.symbols("C n Zw Zr",positive=True)
export("derivative_log_relative_Z_wrt_logC",s.factor(C*s.diff(s.log(C**n*Zw/(C**n*Zr)),C)))
N,H,tin,tout,zprod=s.symbols("N H t_in t_out overlap",real=True)
def offset(t):
    return s.expand(t*(N+N-2*zprod)/2+t*zprod)
export("B_diff_minus_hop_contrast",s.factor(sum(offset(tin)-offset(tout) for _ in range(5))))
m,r,u,p=s.symbols("m r u p",real=True)
masses=[]
for bits in itertools.product([0,1],repeat=5):
    momenta=[s.pi*b for b in bits]
    masses.append([bits,str(s.simplify(m+sum(r*(1-s.cos(k)) for k in momenta)))])
results["corner_masses"]=masses
D,B,S=s.symbols("D B S",positive=True)
def kernel(mass): return S+(B+mass)**2
export("wilson_squared_symbol_contrast_out_minus_in",s.factor(kernel(u)-kernel(-u)))
export("pressure_integrand_in_minus_out",2*s.log(kernel(-u)/kernel(u)))
# Obtain the derivative vertices from the link symbol, subtracting all unchanged directions.
h=s.symbols("h",positive=True)
xi,xj=s.symbols("pi pj",real=True)
g_scalar=1/(h+2*(1-s.cos(xi))+2*(1-s.cos(xj)))
vj=s.diff(1/g_scalar,xj)
export("scalar_current",s.simplify(vj))
export("scalar_contact",s.simplify(s.diff(vj,xj)))
export("scalar_transverse_integrand_times_inverse_G4",s.trigsimp(vj**2*s.diff(g_scalar,xi)**2/(2*g_scalar**4)))
# Fourth Clifford trace: for matrices (a+i gamma.b)(v+i gamma.e) squared.
aa,v,b2,e2,be=s.symbols("a v b2 e2 be",real=True)
# Choose a basis putting e along axis 1, b in axes 1 and 2. Traces are basis invariant.
b1,bx,ej=s.symbols("b1 bx ej",real=True)
pauli1=s.Matrix([[0,1],[1,0]]); pauli2=s.Matrix([[0,-s.I],[s.I,0]])
P=aa*s.eye(2)+s.I*(b1*pauli1+bx*pauli2);V=v*s.eye(2)+s.I*ej*pauli1
export("wilson_trace_over_four",s.factor(s.expand(s.trace(P*V*P*V)/2).subs(bx**2,b2-b1**2)))
export("wilson_current_kinetic",s.diff(s.I*s.sin(xj),xj))
export("wilson_contact_kinetic",s.diff(s.I*s.sin(xj),xj,2))
# Partition differentiation for two arbitrary gauge configurations and two plaquettes.
b1H,b2H=s.Function("b1")(H),s.Function("b2")(H)
A1,A2,B1,B2=s.symbols("A1 A2 B1 B2",real=True)
weights=[s.exp(-A1*b1H-A2*b2H),s.exp(-B1*b1H-B2*b2H)]
export("width_force_times_partition",s.expand(s.diff(sum(weights),H)))
# Normal stress and lattice tail from the link variation, independent of a sampled profile.
l,mid,right,dx,k2=s.symbols("left theta right h kappa2",positive=True)
q=s.symbols("q",positive=True)
action=((mid-l)**2+(right-mid)**2)/(2*dx**2)+k2*mid**2/2
char=s.factor(s.diff(action,mid).subs({mid:1,l:1/q,right:q}))
export("tail_characteristic",char)
export("decaying_root",s.solve(char,q)[0])
e=s.symbols("eps",positive=True)
y=s.symbols("y")
theta=2*s.pi+4*s.atan(y)
pot=1-s.cos(theta)+e*(1-s.cos(theta/2))
slope=s.factor(s.expand_trig(2*pot)/(s.diff(theta,y))**2)
export("continuum_y_prime_squared",slope)
export("continuum_tangent_pole_y",s.solve(s.denom(s.factor(s.diff(theta,y))),y))
# Metric heat kernel coefficient: one minimal one-form, two real scalar ghost components.
dim,curv,xc=s.symbols("dimension R xi")
raw=dim*curv/6-curv
export("gauge_plus_ghost_ratio_to_minimal_scalar",s.cancel((raw-2*curv/6)/(curv/6)))
export("scalar_with_curvature_coupling",curv/6-xc*curv)
out.write_text(json.dumps(results,indent=2)+"\n")
if any(any(row[3]) for row in results["si"]):
    raise ValueError("dimensional balance")
print("SI rows",len(si),"corners",len(masses),"tail characteristic",char)
