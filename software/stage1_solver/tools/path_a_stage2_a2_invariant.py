"""Homogeneous four-form histories in the coordinate X = q-q0.

For xi=1, reflection of the scalar accompanying reversal of the topological
coupling leaves X, its kinetic coefficient and its reduced potential invariant.
Read only the fixed benchmark values. No chemical-potential selection occurs.
"""
from pathlib import Path
import itertools
import json
import sys

from path_a_stage2_a2_cosmology import AI, B, Q0, RM, RR, T_OBS, branch


def main(dest):
    dest.touch(exist_ok=False)
    def emit(label,row):
        line=json.dumps({"object":label,"value":row},allow_nan=False)
        with dest.open("a") as out:
            out.write(line+"\n")
        print(line,flush=True)
    emit("preparation",{"coordinate":"X=q-q0","X_initial":0,"Xdot_initial":0,
        "fixed_mu":Q0-1,"a0":AI,"rho_rad0":RR,"rho_mat0":RM,"t_observe":T_OBS,
        "V":"delta - q0 X + 0.5 (f2 m^2/beta^2 - 1) X^2","kinetic":"f2/beta^2",
        "signed_phi_history":"requires specifying which first integral labels phi"})
    for ratio,bb,m in itertools.product(B["f2_over_A"],B["beta_over_mu_initial"],B["m_phi"]):
        f2,beta=ratio/6,bb*(Q0-1)
        # Calling the linear-plus-quadratic integrator with unit coefficient
        # on X implements the coordinate substitution, at the original physical beta.
        for delta in B["shifts"]:
            row,ok=branch("V1b-written",delta,f2=f2/beta**2,beta=1.,mass=m)
            row.update(model="V1b-invariant",f2=f2,beta=beta,m=m,
                       invariant_kinetic=f2/beta**2,field_coordinate="q_minus_q0")
            row["profile"]["q_minus_q0"]=row["profile"].pop("field")
            row["profile"]["dq_dt"]=row["profile"].pop("velocity")
            emit("branch",row)
            if not ok:
                raise RuntimeError(row["ode_message"])


if __name__=="__main__":
    main(Path(sys.argv[1]))
