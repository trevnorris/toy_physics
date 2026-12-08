"""Per-mixture integrated and weighted observables keyed to the explicit flavor grid."""
import csv
from itertools import product
from m1e_response import OUT
from m1e_census import PRIMARY
from m1e_combine import load_rows,selection
from m1e_spectra import CUTOFFS,REGULATORS,MOMENTS


def main():
    banks={}
    for fam,length in PRIMARY.items():
        source=load_rows(fam,length)
        for h,reg,cut in product((4,6,8),REGULATORS,CUTOFFS):
            banks[fam,h,reg,cut]=selection(source,h,reg,cut)
    cols=("A_tot","A_hom","A_ex","A_loc_peak","A_loc_unit")
    cached={}
    with (OUT/"matter_census.csv").open() as src,(OUT/"matter_census_observables.csv").open("x") as dest:
        wr=csv.writer(dest)
        wr.writerow(("census_row",*cols))
        for idx,r in enumerate(csv.DictReader(src),1):
            fam,h,reg,cut=r["family"],int(r["H"]),r["reg"],float(r["Lambda_a"])
            L=PRIMARY[fam]
            key=tuple(r[k] for k in ("family","H","reg","Lambda_a","m_out","fermion","s","gauge","beta_in","cg"))
            if key not in cached:
                E=banks[fam,h,reg,cut]
                def part(key):
                    return tuple(float(E[key][c]) for c in cols)
                zkey=("Gaussian",None,None,1,None,None,L)
                z=part(zkey)
                t=part(("Qfac",None,None,1,None,None,L)) if fam=="W-DSG-matched" else (0.,)*5
                mo=float(r["m_out"])
                model=r["fermion"]
                if model=="F1":
                    psi=part((model,mo,None,None,None,None,960))
                else:
                    sp=float(r["s"])
                    psi=part((model,mo,1,sp,None,None,round(L/sp)))
                gauge=r["gauge"]
                if gauge.startswith("G3"):
                    v=(-2/3 if gauge=="G3-no-aw" else -.5)*MOMENTS[reg]
                    g=(v,0.,v,v,v/float(E[zkey]["f2_integral"]))
                elif gauge=="G1":
                    g=part(("G1",None,None,1,float(r["beta_in"]),None,L))
                else:
                    cg=int(r["cg"])
                    g=part(("G2",None,None,1,float(r["beta_in"]),cg,L))
                    if gauge=="G2-T2":
                        aw=part(("G2-T2-add",None,None,1,None,cg,L))
                        g=tuple(v+x for v,x in zip(g,aw))
                cached[key]=t,z,psi,g
            theta,z,psi,g=cached[key]
            np_,nz,xi=int(r["Npsi"]),int(r["Nz"]),float(r["xi"])
            vals=[(1-6*xi)*(t+nz*zz)+np_*ps+gg for t,zz,ps,gg in zip(theta,z,psi,g)]
            if abs(vals[2]-float(r["S"]))>1e-11 or abs(vals[0]-vals[1]-vals[2])>1e-10:
                raise ArithmeticError("full census decomposition")
            wr.writerow((idx,*vals))


if __name__=="__main__":
    main()

