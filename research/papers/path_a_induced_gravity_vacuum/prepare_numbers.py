"""Regenerate all measured manuscript values from the compact evidence."""
from decimal import Decimal
from fractions import Fraction
from math import log2
from common import ROOT, guard, read, require, rows, sha, write

def main():
    guard()
    result={}
    def put(key,value,source,selection,fmt=None):
        require(key not in result,key)
        path=ROOT/"evidence"/source
        if isinstance(value,(float,Decimal)):
            text=format(value,fmt or ".16g")
        else:
            text=str(value)
        if "e" in text.lower() and " " not in text and "e" in text and text.rsplit("e",1)[-1].lstrip("+-").isdigit():
            num,power=text.split("e");text=num+r"\times10^{"+str(int(power))+"}"
        result[key]=dict(value=str(value),tex=text,source="evidence/"+source,sha256=sha(path),selection=selection,format=fmt)
    tensor=read(ROOT/"evidence/A1/tensor_compare.json")
    zeros=[v for key,data in tensor.items() if key.startswith("direct_tensor") for row in data["difference"] for v in row]
    require(set(zeros)=={"0"},"tensor matrices")
    put("tensor",len(zeros),"A1/tensor_compare.json","all entries in three direct_tensor difference matrices")
    dim=tensor["updated_parent_dimensions"]["SymPy_residuals"]
    require(all(v==["0"]*4 for v in dim),"dimension closure")
    put("dimension",len(dim),"A1/tensor_compare.json","length of updated parent zero four-vectors")
    s=read(ROOT/"evidence/A1/sharp_all_domains.json")
    margins=[float(v["margin"][0]) for k,v in s.items() if k.endswith("_uniform_bounds")]
    require(len(margins)==s["coverage"]["uniform_families_established"] and min(margins)>0,"sharp margins")
    put("sharp",len(margins),"A1/sharp_all_domains.json","number of positive uniform family margins")
    for key,field in [("bilayers","scalar_preparations"),("euclid","nonzero_physical_poles")]:
        put(key,read(ROOT/"evidence/A1/r3_scalar_stieltjes.json")["coverage"][field],"A1/r3_scalar_stieltjes.json","coverage."+field)
    cap=read(ROOT/"evidence/A1/capped_report_summary.json")["summary"]
    put("candidate",cap["comparison_root_count"],"A1/capped_report_summary.json","summary.comparison_root_count")
    put("bilcut",float(cap["cut_Bromwich_maximum_absolute_difference"]),"A1/capped_report_summary.json","summary.cut_Bromwich_maximum_absolute_difference",".2e")
    for key,name,digits in [("matterportal","portal_p1_m0",3),("photonportal","portal_p2_m0p1",4)]:
        src=f"A1/{name}.json"
        put(key,Decimal(read(ROOT/"evidence"/src)["PV_160_320_dps60"]["g_bound_one_loop"]),src,"PV_160_320_dps60.g_bound_one_loop",f".{digits}e")
    for mass in ("0","0p1","1","10"):
        src=f"A1/portal_p2_m{mass}.json";obj=read(ROOT/"evidence"/src)
        vals=[abs(float(obj[f"PV_{m}_{2*m}_dps60"]["speed_coefficient"])) for m in [20,40,80,160]]
        for tag,i in [("lo",0),("hi",2)]:
            put("pv"+mass+tag,log2(vals[i+1]/vals[i]),src,"adjacent log2 ratio of absolute dps60 PV coefficients, index "+str(i),".2f")
    for row in rows("A3a","gap_critical"):
        if row["xi"]=="0":
            put("scalaron"+str(row["n"]),sum(row["decimal"])/2,"A3a/gap_critical.jsonl",f"minimal scalar n={row['n']}, midpoint",".6f")
    spot=rows("A3a","comparison_clean")[-1]
    put("spot",Decimal(spot["maximumAbsoluteDifference"]),"A3a/comparison_clean.jsonl","verification.maximumAbsoluteDifference",".3e")
    reps=[v for v in rows("A3a","composite_global") if v["case"]["r"]==".05"]
    for n in [2,3]:
        selected=[c for v in reps if v["case"]["n"]==n for c in v["channels"]]
        radii={c["radius"] for c in selected}
        require(len(selected)==6 and len(radii)==1 and all(c["upper"]==c["euclidean"]==0 for c in selected),"global census")
        put("radius"+str(n),radii.pop(),"A3a/composite_global.jsonl",f"r=.05 both channels n={n}")
    for pop in ("PathB","Mix1","Mix2"):
        for n in (2,3):
            f=f"transition_{pop}{n}"
            recs=rows("A3a",f)
            for typ in ("upper","euclidean"):
                rr=[q for q in recs if q["object"]=="bracket" and q["ch"]==0 and q["observable"]==typ and q["counts"][0]==0]
                if not rr:
                    require(any(q["object"]=="no_grid_change" and q["ch"]==0 and q["observable"]==typ and not any(q["counts"]) for q in recs),f)
                    continue
                for name in ["lower","upper"]:
                    x=Fraction(rr[0][name])
                    exact=format(Decimal(x.numerator)/Decimal(x.denominator),"f")
                    put(pop+str(n)+typ+name,exact,"A3a/"+f+".jsonl",f"first {typ} birth ch=0, {name} exact rational")
    summary=[r for r in rows("A3a","measure") if r["object"]=="response"]
    for key,val,selector,fmt in [
        ("slip",max(abs(r["large_r"]["gamma"]-1) for r in summary),"max absolute large_r.gamma minus one",".4e"),
        ("cut",max(r["maximum_absolute_cut_bromwich"] for r in summary),"max maximum_absolute_cut_bromwich",".4e")]:
        put(key,val,"A3a/measure.jsonl",selector,fmt)
    for r in rows("A3a","onsets_bilayer"):
        if r["object"]=="integer_onset" and r["R"]==200:
            b=r["base"]
            put("kk"+str(b["n"])+b["eps"].replace(".",""),r["N_KK_crit"],"A3a/onsets_bilayer.jsonl",str(b)+" R=200")
    for nu in (1,2,3):
        cases=[r for r in rows("A3a","measure") if r.get("case",{}).get("nu")==nu]
        seq=[[r["R200"][1] for r in cases if r["case"]["excess"]==flag] for flag in (False,True)]
        require(seq[0]==seq[1] and len(seq[0])==3,"well counts")
        put("well"+str(nu),",".join(map(str,seq[0])),"A3a/measure.jsonl",f"PT nu={nu}, ch=1, both traces, L=1,2,5")
    cases=rows("A3b","measure")
    cov=next(r for r in cases if r["object"]=="coverage")
    for key,field in (("shiftturn","F2a1_turns"),("phaseturn","F2a2_turns"),("positive","positive_negative_shift")):
        put(key,cov[field],"A3b/measure.jsonl","coverage."+field)
    for name,i,fmt in [("phasefirst",0,".4f"),("phaselast",1,".2f")]:
        put(name,cov["phase_turn_range"][i],"A3b/measure.jsonl",f"coverage.phase_turn_range[{i}]",fmt)
    shift=[r["detail"] for r in cases if r.get("case",{}).get("model")=="F2a1" and r["event"]=="Tobs"]
    for name,count,test in [("expanding",len(shift),"Tobs"),("ghost",sum(q["initial_kinetic_sign"]<0 for q in shift),"Tobs, K_i<0"),
        ("healthy",sum(q["initial_kinetic_sign"]>0 and q["attractor_if_unbounded"]=="0" for q in shift),"Tobs, K_i>0, X_inf=0"),
        ("cond",sum(q["attractor_if_unbounded"]!="0" for q in shift),"Tobs, nonzero X_inf")]:
        put(name,count,"A3b/measure.jsonl","F2a1 "+test)
    neg=[r for r in cases if r["object"]=="F1_case" and r["case"]["delta"]==-0.5]
    for key,count in [("allbath",len(neg)),("initbath",sum(r["case"]["f"]>0 for r in neg))]:
        put(key,count,"A3b/measure.jsonl","F1 D=-0.5 "+key)
    for r in cases:
        if r["object"]=="bath_threshold":
            g={1e-4:"slow",1:"unit",1e4:"fast",1e8:"rapid"}[r["eta"]]
            fluid="rad" if r["w"] else "dust"
            put(g+fluid,r["root"],"A3b/measure.jsonl",f"bath_threshold w={r['w']} eta={r['eta']}",(".2f" if g=="unit" and not r["w"] else ".3e" if g=="rapid" and not r["w"] else ".4g"))
    fast=[v for v in rows("A3b","bath_budget_rad") if v["object"]=="boundary_probe" and v["eta"]==1e8 and v["nonnegative_all_times"] and v["infimum_rho_p"]<0]
    put("noise",fast[0]["infimum_rho_p"],"A3b/bath_budget_rad.jsonl","first positive-classified boundary probe eta=1e8 with negative numerical infimum",".1e")
    for r in rows("A2","round1_figure_endpoints"):
        if r["object"]=="finite_time_comparison":
            q=r["value"];key="rad" if q["w"] else "dust"
            put(key+"change",100*q["fractional_change"],"A2/round1_figure_endpoints.jsonl","100 times fractional_change w="+str(q["w"]),".1f" if q["w"] else ".4f")
    for r in rows("A2","sources"):
        if r["object"]=="bound_neutral":
            v=r["value"]; fine=v["grid"]==513
            put("cassini" if fine else "coarsegamma",v["exterior_gamma_minus_one"],"A2/sources.jsonl",
                f"grid {v['grid']} exterior_gamma_minus_one",".1e" if fine else ".2e")
            put("geff" if fine else "coarsegeff",v["exterior_Geff_over_G"]-1,"A2/sources.jsonl",
                f"grid {v['grid']} exterior_Geff_over_G minus one",".1e")
            if fine:
                put("laue",v["spatial_trace_scaled"],"A2/sources.jsonl","grid 513 spatial_trace_scaled",".2e")
    for r in rows("A3b","static"):
        if r["object"]=="source":
            put("hydro"+("G" if r["source"]=="truncated_gaussian" else "B"),r["radiation_center_over_edge_minus_one"],"A3b/static.jsonl",r["source"]+" radiation_center_over_edge_minus_one",".2e")
    cv=read(ROOT/"evidence/A3b/manifest.json")["conventions"]
    for key,field in [("ai","a_i"),("ri","initialRadiation"),("mi","initialDust"),("tobs","Tobs")]:
        put(key,Decimal(str(cv[field])),"A3b/manifest.json","conventions."+field,".0e")
        result[key]["tex"]=result[key]["tex"].replace("1"+chr(92)+"times","")
    for i,k in enumerate(["rad","dust"]):
        ww=1/3 if i==0 else 0
        data=next(v["value"] for v in rows("A2","round1_figure_endpoints") if v["object"]=="finite_time_comparison" and v["value"]["w"]==ww)
        put(k+"sec",data["secant"],"A2/round1_figure_endpoints.jsonl","finite_time_comparison secant w="+str(ww),".3e")
    for n in (2,3):
        rep=[c for v in reps if v["case"]["n"]==n for c in v["channels"]]
        # Sum the printed midpoint and radius outward in decimal arithmetic.
        from decimal import ROUND_CEILING
        bounds=[]
        for c in rep:
            mid,err=c["rouche_fraction"].strip("[]").split(" +/- ")
            bounds.append(Decimal(mid)+Decimal(err))
        upper=max(bounds).quantize(Decimal(".001"),rounding=ROUND_CEILING)
        put("margin"+str(n),str(upper),"A3a/composite_global.jsonl","outward upper of six exterior remainder fractions at ratio .05")
    rigid=read(ROOT/"evidence/A1/r3_pole_refined8192_eps0p1_s0_fr_n5.json")
    for name,field in [("diskre","real"),("diskim","imag")]:
        put(name,Decimal(rigid["refined_comparison_zero"][field]),"A1/r3_pole_refined8192_eps0p1_s0_fr_n5.json","refined_comparison_zero."+field,".2f")
    put("diskrad",Decimal(rigid["radius_1/5_certified_pole"]["disk_radius"]),"A1/r3_pole_refined8192_eps0p1_s0_fr_n5.json","radius_1/5_certified_pole.disk_radius",".4f")
    write(ROOT/"NUMBER_PROVENANCE.json",result)
    (ROOT/"numbers.tex").write_text("% Generated by prepare_numbers.py\n"+''.join(r"\expandafter\def\csname pval"+key+r"\endcsname{"+a["tex"]+"}\n" for key,a in result.items()))
if __name__=="__main__":
    main()

