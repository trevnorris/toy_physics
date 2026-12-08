"""Fourier raw translation check and sensitivity of the full scalar excess."""
from math import asinh, sqrt
import numpy as np
from scipy.linalg import eigh
from m1e_response import write_csv
from m1e_wall_check import PREPARATIONS
from m1e_spectra import (CUTOFFS, REGULATORS, dsg, factored_potential,
                         kinetic, normal_grid, spectral_weight)


def calculation(family, width, eps, length, ma):
    data = []
    native = {}
    for nodes in (length,480,960):
        spectral = nodes != length
        w = normal_grid(length,nodes)
        _, potential, profile = dsg(w,length,ma,eps)
        kin, k2 = kinetic(nodes,length,spectral)
        if not spectral:
            potential = factored_potential(profile,length/nodes)
        h = kin+np.diag(potential)
        eig, vec = eigh(h,driver="evd")
        ground = eig[0]
        residual = np.linalg.norm(h@vec[:,0]-ground*vec[:,0])
        overlap = abs(vec[:,0]@profile)/np.linalg.norm(profile)
        hom = k2+ma**2*(1+eps/4)
        # Explicit analytic translation restoration for the trace sensitivity only.
        # Preserve the actual unprojected eigenvalue and eigenpair residual.
        eig[0] = 0.
        if eig[1] < 0:
            raise ArithmeticError("negative excited level")
        for cutoff in CUTOFFS:
            for reg in REGULATORS:
                trace = (spectral_weight(eig/cutoff**2,reg).sum()
                         - spectral_weight(hom/cutoff**2,reg).sum())/6
                if not spectral:
                    native[reg,cutoff] = trace
                data.append(dict(family=family,H_over_a=width,eps=eps,ma=ma,Lw_over_a=length,
                    Nw=nodes,operator="Fourier-raw" if spectral else "native-factorized",
                    Lambda_a=cutoff,reg=reg,e0_over_Lambda2=ground/cutoff**2,
                    e1_over_Lambda2=eig[1]/cutoff**2,translation_overlap=overlap,
                    eigenpair_residual_a2=residual,ex_over_hLambda2_xi0=trace,
                    delta_from_native=trace-native[reg,cutoff]))
    return data


def main():
    rows = []
    for width,bias in PREPARATIONS:
        for length in (96,128):
            rows.extend(calculation("W-DSG-matched",width,float(bias),length,.5))
    for eps,length in ((1e-6,340),(1e-3,200),(.1,120),(.5,80)):
        ma = .2
        width = 2*asinh(sqrt((4+eps)/eps))/(ma*sqrt(1+eps/4))
        rows.extend(calculation("W-DSG-wide",width,eps,length,ma))
    write_csv("translation_refined.csv",rows)
    for row in rows:
        if row["family"] == "W-DSG-matched":
            limit = 1e-8 if row["operator"]=="Fourier-raw" else 1e-12
            if abs(row["e0_over_Lambda2"]) >= limit:
                raise ArithmeticError(str(row))


if __name__ == "__main__":
    main()

