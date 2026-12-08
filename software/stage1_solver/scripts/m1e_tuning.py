"""Signed vacuum energies and width forces before applying absolute values."""
import csv
from itertools import product
from math import pi
from m1e_response import OUT,write_csv
from m1e_census import PRIMARY,EPS
from m1e_combine import load_rows,selection
from m1e_comparisons import csvrows


def summarize(values,den):
    total=sum(values.values())
    abs_sum=sum(map(abs,values.values()))
    return dict(theta=values.get("theta",""),z=values["z"],psi=values["psi"],
                gauge=values.get("gauge",""),signed_sum=total,denominator=den,
                ratio=abs(total)/den,cancellation=abs(total)/abs_sum if abs_sum else "")


def main():
    area,force=[],[]
    for family,length in PRIMARY.items():
        native=load_rows(family,length)
        scan=csvrows(f"energy_scan_{family}.csv")
        for secrow in csvrows(f"lattice_{family}_H6_s1_IR0.csv"):
            if secrow["reference"]=="excess" and secrow["method"]=="Duffy" and secrow["N_par"]=="48":
                scan.append(dict(H="6",sector=secrow["sector"],N_par="48",E_ex_a4=secrow["energy_a4"]))
        ma=.5 if family=="W-DSG-matched" else .2
        epsilons=(EPS[6],) if family=="W-DSG-matched" else (1e-6,1e-3,.5)
        regs=("PV3","G","lattice")
        for reg in regs:
            datareg="PV3" if reg=="lattice" else reg
            gauges=(("none",""),) if reg=="lattice" else (
                ("none",""),("G1",""),*((m,c) for m in ("G2-T1","G2-T2") for c in (1,2,3)),
                ("G3-no-aw",""),("G3-plus-aw",""))
            fermions=(("Wilson",1),) if reg=="lattice" else (("F1",0),("F2",1),("F3",.1))
            for (gauge,cg),(fermion,s) in product(gauges,fermions):
                cell=dict(family=family,Lw=length,reg=reg,fermion=fermion,s=s,gauge_model=gauge,cg=cg,
                          beta_in=1.27,m_out=1.87,ma=ma,Ktheta_m_a4=1)
                energies={}
                for h in (4,5.5,6,6.5,8):
                    E=selection(native,h,datareg,1.)
                    get=lambda key:float(E[key]["E_ex_a4"])
                    z=E["Gaussian",None,None,1,None,None,length]
                    H_eff=float(z["H_eff"])
                    if reg=="lattice":
                        parts={r["sector"]:float(r["E_ex_a4"]) for r in scan
                               if int(r["N_par"])==48 and float(r["H"])==h}
                    else:
                        parts={"z":float(z["E_ex_a4"])}
                        if family=="W-DSG-matched":
                            parts["theta"]=get(("Qfac",None,None,1,None,None,length))
                        key=(fermion,1.87,None,None,None,None,960) if fermion=="F1" else (
                             fermion,1.87,1,s,None,None,round(length/s))
                        parts["psi"]=get(key)
                        if gauge=="G1":
                            parts["gauge"]=get(("G1",None,None,1,1.27,None,length))
                        if gauge.startswith("G2"):
                            parts["gauge"]=get(("G2",None,None,1,1.27,cg,length))
                            if gauge=="G2-T2":
                                parts["gauge"]+=get(("G2-T2-add",None,None,1,None,cg,length))
                        if gauge.startswith("G3"):
                            # Use the definition of V3 at zero directly, shared with every smooth block.
                            from m1e_spectra import spectral_weight
                            moment=float(spectral_weight(0.,reg,True))
                            parts["gauge"]=-(2 if gauge=="G3-no-aw" else 3)*moment/(32*pi**2)
                    energies[h]=parts
                    for eps in epsilons:
                        area.append(dict(**cell,H=h,H_eff=H_eff,eps_pressure=eps,
                            **summarize(parts,2*eps*ma*H_eff)))
                for lo,hi in ((4,8),(5.5,6.5)):
                    # Physical wall-opening pressure F=-dE/dH.
                    parts={k:-(energies[hi][k]-v)/(hi-lo) for k,v in energies[lo].items()}
                    for eps in epsilons:
                        force.append(dict(**cell,H_lo=lo,H_hi=hi,DeltaH=(hi-lo)/2,eps_pressure=eps,
                            **summarize(parts,2*eps*ma)))
    write_csv("vacuum_area.csv",area)
    write_csv("vacuum_force.csv",force)


if __name__=="__main__":
    main()

