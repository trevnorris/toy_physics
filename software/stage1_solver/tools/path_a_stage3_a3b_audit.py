"""Orientation, dimensions, projected perturbations and the missing global Ward variation."""
import itertools
import sympy as s
from path_a_stage3_a3b_common import Ledger
out=Ledger("audit_sympy")
epssum=sum(-s.LeviCivita(*idx)**2 for idx in itertools.permutations(range(4)))
out.emit("four_form",contraction=epssum,lagrangian_coefficient=-epssum/24)
lam,m4,ell,Vol,D,T=s.symbols("Lambda M4 ell Vol D T",nonzero=True)
y=s.symbols("y");matter=s.Function("Lm");sig=s.Function("sigma")
scaled=ell**4*matter(y/ell**2)
ward=s.factor(ell*s.diff(scaled,ell)-(4*scaled-2*y*s.diff(scaled,y)))
surface=sig(lam/(ell**4*m4));conj=s.diff(surface,lam)
out.emit("conditional_two_variable_control",ward=ward,sigma_ward=s.factor(ell*s.diff(surface,ell)+4*lam*conj),
         global_lambda=s.solve(-Vol*T-4*lam*Vol,lam)[0],averaged_shift=s.expand(D-(T+4*D)/4+T/4),
         scale_variation_present_in_stipulated_action=False)
qq,rr,h,w,k,eta,H=s.symbols("dv dp h w k eta H");u=s.symbols("u");v=s.symbols("v")
# Unperturbed rest frame permits a constant energy flux in a frozen local chart while h changes.
dot_h=(1+w)*eta*v
out.emit("evolving_rest_frame",velocity_damping=dot_h/h,canonical_acoustic_source=s.factor(-eta**2*qq-s.I*k*(s.I*k*(qq-w*rr))+w*k**2*rr),
         significant="j=h velocity has constant-coefficient principal equations in flat fixed metric")
r=s.Matrix([1,-1,-2,0]);L=s.Matrix([0,1,0,0]);tm=s.Matrix([0,0,1,0]);q=s.Matrix([1,-3,0,0]);P=(r+2*L)/2;M=r-q
dims={"Euler":(r-L,r-L),"Q_time":(r-tm,r-tm),"Q_length":(r-L,r-tm-(L-tm)),"shift_EL":(r-P, P-2*L),
      "phase_force":(r-P,M-P+q),"P_X":(0*r,r-r),"K":(0*r,r-r),"cs2":(0*r,0*r),"UC":(-2*L,r-(r+2*L)),
      "global_volume":(4*L,(r+4*L)-r),"Xi":(r-2*q,r-2*q),"beta_over_mu":(-P,(M-P)-M),
      "flux":(M,(r-2*q)+q),"hydrostatic":(r-L,r-L),"time_rate":(-tm,-L+(L-tm))}
out.emit("dimensional_closure",terms={k:list(i-j) for k,(i,j) in dims.items()},units="M,L,T,Q")
