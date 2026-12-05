"""Off-shell stress conservation and rest-frame projections in a local inertial chart."""
import json
from pathlib import Path
import sys
import sympy as s


def main(dest):
    dest.touch(exist_ok=False)
    def emit(k,v):
        line=json.dumps({"object":k,"value":v},default=str)
        with dest.open("a") as out:out.write(line+"\n")
        print(line,flush=True)
    eta=s.diag(1,-1,-1,-1);q,K=s.symbols("q K"); V=s.Function("V")(q)
    p=s.Matrix(s.symbols("p:4")); jets=s.Matrix(4,4,lambda i,j:s.Symbol(f"q{min(i,j)}{max(i,j)}"))
    perturb=s.Matrix(4,4,lambda i,j:s.Symbol(f"g{min(i,j)}{max(i,j)}"))
    L=K*(p.T*eta*p)[0]/2-V
    # Variation with respect to a symmetric inverse-metric jet, including the volume.
    delta=K*(p.T*perturb*p)[0]/2-L*s.trace(eta*perturb)/2
    stress=s.Matrix(4,4,lambda i,j:s.diff(delta,perturb[i,j])*(2 if i==j else 1))
    def deriv(expr,i):
        return s.diff(expr,q)*p[i]+sum(s.diff(expr,p[k])*jets[i,k] for k in range(4))
    div=s.Matrix([sum(eta[i,i]*deriv(stress[i,j],i) for i in range(4)) for j in range(4)])
    field=sum(deriv(s.diff(L,p[i]),i) for i in range(4))-s.diff(L,q)
    emit("covariant_scalar",{"metric_variation":delta,"stress_covariant":stress,"EL":field,
           "divergence_lower_index":div.applyfunc(s.factor),"identity":(div-field*p).applyfunc(s.factor)})
    w,rho,theta,Q=s.symbols("w rho theta Q")
    dr=s.symbols("d_rho:4");du=s.Matrix(4,4,lambda i,j:0 if j==0 else s.Symbol(f"du{i}{j}"))
    vel=s.Matrix([1,0,0,0])
    fluid=(1+w)*rho*vel*vel.T-w*rho*eta
    divergence=[]
    for nu in range(4):
        terms=sum((1+w)*(dr[i]*vel[i]*vel[nu]+rho*(du[i,i]*vel[nu]+vel[i]*du[i,nu]))
                  -w*dr[i]*eta[i,nu] for i in range(4))
        divergence.append(s.factor(terms+Q*vel[nu]))
    emit("fluid_local_rest_frame",{"stress":fluid,"divergence_plus_Q_u":divergence,
         "empty_spatial_linear_operator":[eq.subs(rho,0) for eq in divergence[1:]]})
    # TT kinetic Hessian from the EH time-derivative term in ADM, positive spatial metric.
    aa,dh,A=s.symbols("a dh A",positive=True)
    gij=s.eye(3)*aa**2
    dg=s.Matrix([[0,dh,0],[dh,0,0],[0,0,0]])*aa**2
    extr=gij.inv()*dg/2
    kinetic=A*aa**3*(s.trace(extr*extr)-s.trace(extr)**2)
    emit("tensor_kinetic",{"delta_K_mixed":extr,"kinetic_one_cross_polarization":kinetic,
           "coefficient_per_contracted_hij":s.simplify(kinetic/(2*dh**2*aa**3))})
    rate,rv,dp,kk,sl,ent,velx,H=s.symbols("eta rho_v drho_p k s enthalpy v H")
    # A vacuum-frame locked compressive mode must satisfy both vacuum-gradient components.
    dv=s.Symbol("drho_v"); source=-rate*rv
    emit("feedback_local_frame",{"vacuum_temporal":(sl+rate)*dv,
        "vacuum_spatial":s.I*kk*dv+source*velx,
        "reaction_exponent":s.solve((sl+rate)*dv,sl),"empty_background_localized_mode":
        s.solve([s.I*kk*dv,(sl+rate)*dv],dv),"bare_fluid_principal":
        s.factor(s.det(s.Matrix([[sl,s.I*kk*ent],[s.I*kk*w,ent*sl]])))})
    # Independently characterize the conditions needed for a static Einstein reference.
    q0,beta,xi=s.symbols("q0 beta xi",positive=True)
    emit("static_initial_tadpoles",{"V1a_cons_or_wave":-xi*q0,"V1b_written":-beta*q0,
        "chemical":-rate*(q0-q0),"V2b_initial_zero_shift":-rate*s.Integer(0)})


if __name__=="__main__":main(Path(sys.argv[1]))
