"""Remaining feedback-frame and static initial-state objects after covariant stress emission."""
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
    rate,rv,dp,kk,sl,ent,velx,H=s.symbols("eta rho_v drho_p k s enthalpy v H")
    # A vacuum-frame locked compressive mode must satisfy both vacuum-gradient components.
    dv=s.Symbol("drho_v"); source=-rate*rv
    emit("feedback_local_frame",{"vacuum_temporal":(sl+rate)*dv,
        "vacuum_spatial":s.I*kk*dv+source*velx,
        "reaction_exponent":s.solve((sl+rate)*dv,sl),"empty_background_localized_mode":
        [solution[dv] for solution in s.solve([s.I*kk*dv,(sl+rate)*dv],dv,dict=True)],"bare_fluid_principal":
        s.factor(s.det(s.Matrix([[sl,s.I*kk*ent],[s.I*kk*w,ent*sl]])))})
    # Independently characterize the conditions needed for a static Einstein reference.
    q0,beta,xi=s.symbols("q0 beta xi",positive=True)
    emit("static_initial_tadpoles",{"V1a_cons_or_wave":-xi*q0,"V1b_written":-beta*q0,
        "chemical":-rate*(q0-q0),"V2b_initial_zero_shift":-rate*s.Integer(0)})


if __name__=="__main__":main(Path(sys.argv[1]))
