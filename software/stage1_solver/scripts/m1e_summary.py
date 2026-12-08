"""Machine-readable verification and headline slices from sealed-stage measurements."""
from collections import Counter
import csv
import json
from math import pi,sqrt,isclose
from m1e_response import OUT
from m1e_comparisons import csvrows

HISTORY="af463d088fec7ebf295c77f71e0906cde3aded8720275465b969b00a583381de"


def match(row,**keys):
    for k,v in keys.items():
        if isinstance(v,(int,float)):
            if row[k]=="" or float(row[k])!=v:
                return False
        elif row[k]!=v:
            return False
    return True


def pick(rows,**keys):
    found=[r for r in rows if match(r,**keys)]
    if len(found)!=1:
        raise ValueError((keys,len(found)))
    return found[0]


def maxabs(rows,k):
    return max(abs(float(r[k])) for r in rows)


def main():
    out=dict(partial_stop_manifest_sha256=HISTORY)
    cc=csvrows("continuum_response.csv")
    out["continuum"]=dict(cases=len(cc),max_residual=maxabs(cc,"absolute_difference"),
        max_precision_spread=maxabs(cc,"precision_spread"),max_Pi0=maxabs(cc,"Pi0"),
        max_gauge_residual=maxabs(csvrows("gauge_normalization.csv"),"residual"))
    tr=csvrows("translation_refined.csv")
    large=[r for r in tr if r["family"]=="W-DSG-matched"]
    spec=[r for r in large if r["operator"]=="Fourier-raw"]
    fac=[r for r in large if r["operator"]=="native-factorized"]
    orig=pick(csvrows("translation_check.csv"),H_over_a=6,Lw_over_a=96,Lambda_a=1)
    out["translation"]=dict(max_native=maxabs(fac,"e0_over_Lambda2"),max_Fourier=maxabs(spec,"e0_over_Lambda2"),
        refined_tests=len(spec)//3,native_tests=len(fac)//3,old_native_raw=float(orig["raw_e0"]),
        old_native_factorized=float(orig["fac_e0"]),wide_Fourier_max=maxabs(
             [r for r in tr if match(r,family="W-DSG-wide",operator="Fourier-raw")],"e0_over_Lambda2"))
    out["thin"]=dict(max_unextrapolated_error=maxabs(csvrows("thin_final_mesh.csv"),"difference"),
        benchmarks={reg:pick(csvrows("thin_continuum.csv"),reg=reg,M=M)["deficit"]
                    for reg,M in (("PV2",1000),("PV3",30),("G",10),("sharp",4))})
    counts=Counter()
    anchors=[]
    with (OUT/"matter_census.csv").open() as f:
        for r in csv.DictReader(f):
            val=float(r["S"])
            if bool(r["Lambda_over_MPl"])!=(val>0) or int(r["sub_Planckian"])!=(val>2*pi):
                raise ArithmeticError("Planck statuses")
            if val>0 and not isclose(float(r["Lambda_over_MPl"]),sqrt(2*pi/val),rel_tol=2e-15):
                raise ArithmeticError("Planck ratio")
            counts["total"]+=1
            counts["positive"]+=int(val>0)
            counts["sub_Planckian"]+=int(val>2*pi)
            counts[r["set"]]+=1
            if match(r,family="W-DSG-matched",H=6,xi=0,m_out=1.87,fermion="F1",gauge="G1",
                     beta_in=1.27,Lambda_a=1,Npsi=1) and int(r["Nz"]) in (1,94,199,304,514):
                anchors.append(r)
    out["matter_census"]=dict(counts=counts,anchor=anchors)
    frows=csvrows("fermion_scaling.csv")
    out["fermion"]=[r for r in frows if match(r,family="W-DSG-matched",H=6,Lambda_a=1,s=1)]
    fits=csvrows("gauge_extrapolation.csv")
    out["G1_fit"]=[r for r in fits if match(r,family="W-DSG-matched",H=6,reg="PV3",Lambda_a=1,beta_in=1.27)]
    secs=csvrows("sector_W-DSG-matched_96.csv")
    out["G2_bound_mass"]=sqrt(float(pick(secs,H=6,sector="Proca",reg="PV3",Lambda_a=1,beta_in=1.27,cg=1)["e0_raw"]))
    conv=csvrows("lattice_convergence.csv")
    independent=csvrows("lattice_scalar_independent.csv")
    verts=csvrows("wilson_vertices.csv")
    out["lattice"]=dict(primary_pass=sum(r["primary_refinement_pass"]=="True" for r in conv),cells=len(conv),
        tensor_misses=[r for r in conv if r["tensor_agrees"]!="True"],
        scalar_max_normalized_error=max(abs(float(r["difference"]))/float(r["tolerance"]) for r in independent),
        scalar_worst_abs=maxabs(independent,"difference"),
        direct_vertex_max=maxabs(verts,"delta"),M1d_symbol_max=maxabs([r for r in verts if r["M1d_flat_max"]!=""],"M1d_flat_max"),
        three_sector=pick(csvrows("matched_three_sector.csv"),reg="PV3",Lambda_a=1,xi=0))
    srows=csvrows("quenched_TT.csv")
    raw=csvrows("quenched_fft.csv")
    out["exploratory_quenched"]=dict(snapshots=len({r["snapshot"] for r in raw}),cells=len(srows),
        zero_se=sum(r["zero_SE"]=="True" for r in srows),min_SNR=min(float(r["SNR"]) for r in srows if r["SNR"]),
        max_SNR=max(float(r["SNR"]) for r in srows if r["SNR"]),
        sample_SE_difference=max(abs(float(r["SE_sample"])-float(r["SE_jack"])) for r in srows if r["SE_sample"]))
    if counts["total"]!=440640 or len(anchors)!=15 or len(spec)//3!=60:
        raise ArithmeticError("coverage")
    out["force_anchor"]=[r for r in csvrows("vacuum_force.csv") if match(r,family="W-DSG-matched",DeltaH=.5) and (
        match(r,fermion="F1",gauge_model="G1") or r["reg"]=="lattice")]
    out["area_anchor"]=[r for r in csvrows("vacuum_area.csv") if match(r,family="W-DSG-matched",H=6) and (
        match(r,fermion="F1",gauge_model="G1") or r["reg"]=="lattice")]
    for name in ("continuation","vertex"):
        a=json.loads((OUT/(name+"_sympy.json")).read_text())
        b=json.loads((OUT/(name+"_wolfram.json")).read_text())
        if b["kernelMessages"] or a!=b["identities"] or set(a.values())!={"0"}:
            raise ArithmeticError(name)
    with (OUT/"summary.json").open("x") as f:
        json.dump(out,f,indent=2,allow_nan=False)
        f.write("\n")


if __name__=="__main__":
    main()

