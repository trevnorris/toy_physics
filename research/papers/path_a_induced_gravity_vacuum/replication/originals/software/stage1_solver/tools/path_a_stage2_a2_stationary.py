"""Independent algebra for late stationary branches, open transport and source poles."""
from pathlib import Path
import json
import sys
import sympy as s


def main(dest):
    dest.touch(exist_ok=False)
    def emit(key,data):
        line=json.dumps({"object":key,"value":data},default=str)
        with dest.open("a") as out:
            out.write(line+"\n")
        print(line,flush=True)
    q,q0,u,d=s.symbols("q q0 X Delta",real=True)
    l,xi,f2,b,m,aa=s.symbols("lambda xi f2 beta m A",positive=True)
    for label,V,x in [
        ("q_literal",d-xi*(q**2-q0**2)/2,q),
        ("q_quartic",d-xi*(q**2-q0**2)/2+l*(q**2-q0**2)**2/4,q),
        ("four_form_fixed_mu_X",d-q0*u+(f2*m**2/b**2-1)*u**2/2,u)]:
        force=s.diff(V,x)
        rows=[]
        for root in s.solve(force,x):
            v=s.factor(V.subs(x,root))
            rows.append({"field":root,"V":v,"curvature":s.factor(s.diff(force,x).subs(x,root)),
                         "dH2_dshift_if_admissible":s.diff(v/(6*aa),d)})
        emit(label,{"V":V,"stationarity":force,"branches":rows})
    emit("four_form_symmetric_mass_relation",{"gradient_at_flat_curvature":s.factor(
        s.diff(d-q0*u+(f2*m**2/b**2-1)*u**2/2,u).subs(m**2,b**2/f2))})
    h,k,R,sgn,gain,gamma,t,sigma,dr=s.symbols("H k R sign gain Gamma t sigma Delta_rho")
    yy=s.Function("y")(t)
    sol=s.dsolve(s.diff(yy,t)+sgn*gain*gamma*yy,ics={yy.subs(t,0):dr})
    emit("open_bare_transport",{"solution":sol,"rate":sgn*gain*gamma,
        "unit_gain_rate_over_Planck":s.Rational(1,10)**18/s.Integer(10)**43})
    k2,m2,K=s.symbols("k2 m2 K")
    # Static, stationary minimally coupled vacuum. Direct mixing = mixed variation
    # of a scalar Lagrangian and metric-independent matter parameters at a critical field.
    g,w,J,V0=s.symbols("metric volume J V0")
    flat_lagr=w*(K*k2*u**2/2+V0+m2*u**2/2)+J*g
    mixed=s.diff(flat_lagr,u,w).subs(u,0)
    emit("stationary_source_response",{"delta2_L_field_volume":mixed,
         "delta2_L_field_source":s.diff(flat_lagr,u,J),"scalar_inverse_propagator":s.diff(flat_lagr,u,2),
         "matter_residue_from_mixing":s.factor(mixed**2/(K*k2+m2))})


if __name__=="__main__":
    main(Path(sys.argv[1]))
