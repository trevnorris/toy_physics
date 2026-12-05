"""Algebraic projections, constrained variations and principal symbols in E2 conventions."""
import sympy as s
from path_a_stage3_a3b_common import Ledger

out=Ledger("sympy")
def sy(names):return s.symbols(names)
def emit(tag,**expr):out.emit(tag,**{k:s.factor(v) if isinstance(v,s.Expr) else v for k,v in expr.items()})
# Metric compatibility makes pointwise rest-frame tensor projection sufficient.
w,b,Q,H,eta,k,z,h,vr,pr,acc,gradv,gradp=sy("w b Q H eta k s h drhov drhop a gradv gradp")
g=s.diag(1,-1,-1,-1);u=s.Matrix([1,0,0,0]);proj=s.eye(4)-u*(u.T*g)
V=s.Matrix(sy("V0 V1 V2 V3"));P=s.Matrix(sy("P0 P1 P2 P3"));U=s.Matrix([0,*sy("a1 a2 a3")])
div=(Q+H*h)*u+h*U-g*P+g*V
out.emit("projector",idempotency=list(proj*proj-proj),transverse=list(proj*u),
         projected_lower=list(g*proj*div),gradient_residual=list(g*proj*div-(h*g*U-proj*P+proj*V)))
# Newtonian gauge ds²=(1+2Phi)dt²-a²(1-2Psi)dx². V = physical peculiar velocity, theta=div(V)/a.
a,phi,psid,Tv,Tp,Vdot,Pdot,Vbg,Pbg,theta,thetad,dh=sy("a Phi Psidot Vdot pdot DRv DRp rv rp theta thetad hdot")
rvdot=-eta*Vbg; pdot=-3*H*h-rvdot
energy_v=Tv-phi*rvdot+eta*vr
energy_p=Tp-phi*pdot+3*H*(1+w)*pr+h*(theta-3*psid-3*H*phi)-eta*vr
mom=h*(thetad+2*H*theta)+((w*pdot)-rvdot)*theta-(k/a)**2*(h*phi+w*pr-vr)
emit("newtonian_gauge",vacuum=energy_v,fluid=energy_p,total_energy=energy_v+energy_p,
     momentum_div=mom,weighted_momentum_residual=mom-(h*thetad+((1+w)*pdot+5*H*h)*theta-(k/a)**2*(h*phi+w*pr-vr)))
G,Psi,phid,psidd,Hd,ptot,dtot,momtot=sy("G Psi Phidot Psidd Hdot dPtot drhotot momentum_div_tot")
emit("metric_constraints",hamiltonian=(k/a)**2*Psi+3*H*(psid+H*phi)+4*s.pi*G*dtot,
     momentum=(k/a)**2*(psid+H*phi)-4*s.pi*G*momtot,slip=Psi-phi,
     pressure=psidd+H*(phid+3*psid)+(2*Hd+3*H**2)*phi-4*s.pi*G*ptot)
ik=s.I*k
rest=s.Matrix([[z+eta,0,0],[-eta,z,ik],[ -ik,ik*w,z]])
vel=rest*s.diag(1,1,h);evol=vel.copy();evol[2,2]+=dh
emit("longitudinal",momentum_det=rest.det(),velocity_det=vel.det(),evolving_velocity_det=evol.det(),
     evolving_velocity_minus_stipulated=evol.det()-h*(z+eta)*(z*z+w*k*k),principal_speeds="0, +/-sqrt(w) at nonzero enthalpy")
N,r,dr,phiR,rhoR=sy("N r dr PhiR rhoR");Z=s.symbols("Z",positive=True)
profile=rhoR*Z**(-(1+w)/w)
emit("hydrostatic",lapse_form=s.simplify(w*Z*s.diff(profile,Z)+(1+w)*profile),linear_response=s.diff(profile,Z).subs(Z,1),
     dust_force=rhoR*gradp,empty_static=eta*vr)
n,ai,D,F,B,t,v,p,dota=sy("n ai D f B t rv p adot")
emit("comoving_bath",integrating_factor_residual=s.expand(n*H*a**n*p+a**n*(-n*H*p+eta*v)-a**n*eta*v),
     vacuum=s.diff(D*s.exp(-eta*t),t)+eta*D*s.exp(-eta*t),at_zero_pressure_derivative=eta*v,
     y_accel_residual=s.expand((n/2)*(-(4*vr+3*pr+n*p)/2)+(n**2/4)*(vr+pr+p+v)-n*((n-4)*vr+(n-3)*pr+n*v)/4))
X,q,qm,q0,mu,xi,kx,beta,psi,c1,c2,e0,vel0=sy("X q qm q0 mu xi kappa beta psi c1 c2 e0 v")
A,Bc,Cc=sy("A b d")
epsilon=e0+xi*(q-qm)**2/2
for key,source in (("F2a1",kx*X),("F2a2",beta*psi)):
    L=c1*X+c2*X**2+(mu+source)*q-epsilon-D
    qsol=s.solve(s.diff(L,q),q)[0]
    red=s.expand(L.subs(q,qsol).subs(mu,xi*(q0-qm)).subs(e0,xi*(q0**2-qm**2)/2))
    px=s.diff(red,X);kin=px+2*X*s.diff(px,X);energy=2*X*px-red
    emit(key,flux=s.diff(L,q),q=qsol,reduced=red,gradient=px,kinetic=kin,cs2=px/kin,
         energy=energy,shift_slope=s.diff(energy,D)/(6*A),phase_force=s.diff(red,psi),potential_tadpole=-s.diff(red,psi).subs(psi,0),
         velocity_hessian=s.diff(red.subs(X,vel0**2/2),vel0,2)-kin.subs(X,vel0**2/2))
j=(Bc+Cc*vel0**2)*vel0;E=D+Bc*X+3*Cc*X**2
emit("stationary",J=j,dJ=s.diff(j,vel0),upperRoot=-Bc/(2*Cc),rho0=E.subs(X,0),rhoStar=E.subs(X,-Bc/(2*Cc)),
     slopeStar=s.diff(E.subs(X,-Bc/(2*Cc)),D)/(6*A),deltaX=vel0*pr-vel0**2*phi,
     deltaRhoAtStar=(Bc+6*Cc*X).subs(X,-Bc/(2*Cc))*(vel0*pr-vel0**2*phi))
# R from the trace of the E2-sign equation. Differentiate the trace-free equation.
R,T,Lam,dR,dT,Vol,sp1,sp2,M4=sy("R T Lint dR dT Vol sigma1 sigma2 M4")
emit("unimodular",divergence=dR/4-dT/(8*A),invariant=R-T/(2*A),trace_of_parent=-R+4*Lam+T/(2*A),
     fixed_constant=s.diff(Lam/3+D/(6*A),D),fixed_initial=s.diff((Lam-D/(2*A))/3+D/(6*A),D))
emit("global",lambda_variation=-Vol+sp1/M4,linear_response_fixed_geometry=-sp2/M4**2,
     matter_trace_conjugate_equation="absent",combined_metric_source=Lam+D)
Bop=s.Matrix([[eta,0],[-eta,n*H]])
lin=s.eye(2)*z+Bop;adj=-s.eye(2)*z+Bop.T
out.emit("helmholtz",difference=str(lin-adj),principal=str(2*s.eye(2)),spatial_symbol="velocity and pressure gradients do not change the material time symbol in the density block")
p1,p2,x,y=sy("p1 p2 x y");lag=s.log(x)*p2-eta*(x+y)
emit("multiplier_control",variation_x=s.diff(lag,x),variation_y=s.diff(lag,y)-s.diff(s.diff(lag,p2),x)*p1)
# Dimensions in M,L,T,Q. In x^0=ct each derivative has length^-1.
rho=s.Matrix([1,-1,-2,0]);length=s.Matrix([0,1,0,0]);time=s.Matrix([0,0,1,0]);qD=s.Matrix([1,-3,0,0])
psiD=(rho+2*length)/2;muD=rho-qD
dims={"psi":psiD,"X":2*psiD-2*length,"A":rho+2*length,"q":qD,"xi":rho-2*qD,"mu":muD,"c1":0*rho,
      "c2":-rho,"kappa":-qD,"beta":muD-psiD,"Gamma_time":-time,"eta_length":-length,"Lambda_int":-2*length,
      "mu4":rho,"sigma":rho+4*length}
out.emit("dimensions",exponents={k:list(v) for k,v in dims.items()},actionResiduals=[list(i-rho) for i in (dims["X"],dims["c2"]+2*rho,dims["kappa"]+rho+qD,dims["beta"]+psiD+qD,muD+qD,dims["A"]-2*length)],exchangeResidual=list((rho-time)-(rho+dims["Gamma_time"])))
