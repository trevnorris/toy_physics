"""Table selectors for the manuscript and their byte-pinned provenance."""
import gzip
import json
from math import gamma,sqrt
from common import ROOT,guard,read,sha,write,require

def rows(path):
    return [json.loads(line) for line in (ROOT/path).read_bytes().splitlines()]
def radiation_era_fraction(row):
    n = row["n"]
    ref = 1e24 if n == 4 else 1e20
    hi = sqrt(1e24 + 1e20 + ref*row["root"] - .5)
    return .5/ref * gamma(1+n/2) * (2*hi/row["eta"])**(n/2)

def main():
    guard()
    values={}
    def put(key,x,path,selector,style=".4g"):
        value=format(x,style)
        if "e" in value:
            m,power=value.split("e");value=m+r"\times10^{"+str(int(power))+"}"
        values[key]=dict(value=x,tex=value,source=path,sha256=sha(ROOT/path),selector=selector)
    scanpath="results/scan.jsonl";scan=rows(scanpath);ridges=read(ROOT/"results/ridge.json")
    put("points",len(scan),scanpath,"number of forward roots","d")
    for n,tag in ((4,"r"),(3,"m")):
        for i,eta in enumerate((.0001,1.,1e4,1e8)):
            row=next(r for r in scan if r["n"]==n and r["eta"]==eta)
            put(tag+str(i),row["root"],scanpath,f"n={n}, eta={eta}, refined fraction")
            if row["fine"]["crunch"]:
                for k in ("turn","end"):put(tag+str(i)+k,row["fine"][k],scanpath,f"n={n}, eta={eta}, {k}",".2f")
        estimate=radiation_era_fraction(row)
        put(tag+"asy",estimate,scanpath,f"gamma moment n={n}, fast root H_i, eta=1e8")
        put(tag+"err",100*(row["root"]-estimate)/row["root"],scanpath,f"relative asymptotic error n={n}",".2f")
        edge=next(r for r in ridges if r["f"]==1e18 and r["n"]==n)
        put(tag+"center",edge["limiting_rate"],"results/ridge.json",f"first Bessel zero n={n}",".7f")
        put(tag+"width",edge["right"][1]-edge["left"][0],"results/ridge.json",f"failure band span at f=1e18 n={n}",".2e")
    src="evidence/A3b/measure.jsonl";measure=rows(src)
    cases=[r for r in measure if r["object"]=="scalar_case"]
    shift=[r for r in cases if r["case"]["model"]=="F2a1"];phase=[r for r in cases if r["case"]["model"]=="F2a2"]
    expanding=[r for r in shift if r["event"]=="Tobs"]
    put("healthy",sum(r["detail"]["attractor_if_unbounded"]=="0" and r["detail"]["initial_kinetic_sign"]>0 for r in expanding),src,"expanding zero current, positive K","d")
    put("cond",sum(r["detail"]["attractor_if_unbounded"]!="0" for r in expanding),src,"expanding nonzero kinetic root","d")
    put("ghost",sum(r["detail"]["initial_kinetic_sign"]<0 for r in expanding),src,"expanding negative K","d")
    put("turns",len(shift)-len(expanding),src,"shift turnarounds","d")
    put("phase",sum(r["event"]=="turnaround" for r in phase),src,"phase turnarounds","d")
    signs="evidence/A3b/signs.jsonl";grid=rows(signs)
    for k,val in (("pos",sum(r["nonnegative"] for r in grid)),("initial",sum(r["f"]>0 for r in grid)),("total",len(grid))):
        put(k,val,signs,k,"d")
    source="evidence/A2/round1_figure_endpoints.jsonl"
    for r in rows(source):
        if r["object"]=="finite_time_comparison":
            v=r["value"];tag="rad" if v["w"] else "dust"
            put(tag+"change",100*v["fractional_change"],source,"signed relative H^2 at t=1e4", ".1f" if v["w"] else "+.4f")
    path="results/radial.json";rad=read(ROOT/path)
    for name,s in (("truncated_gaussian","g"),("bound_neutral","d")):
        row=rad[name]
        for field in ("gamma","force"):
            for i,x in enumerate(row[field]["values"]):
                put(s+field+str(i),x,path,name+" "+field+f" grid index {i}",".2e" if x else ".0f")
            if row[field]["limit"] is not None:
                x=row[field]["limit"];put(s+field+"lim",x,path,name+" "+field+" empirical Aitken delta-squared",".2e" if x else ".0f")
        put(s+"hydro",row["central_radiation"],path,name+" hydrostatic center",".2e")
    profile_path="evidence/neutral_up.json.gz"
    with gzip.open(ROOT/profile_path) as source:
        surface=json.load(source)["rows"][0]["surface_stress"]
    put("surface",surface,profile_path,"row 0: surface_stress = 4 pi R^3 p_r(R), unscaled source units",".2e")
    neutral=rad["bound_neutral"]
    for k in ("slip","force"):
        put("flux"+k,neutral["exterior_quadrature"][k],path,"neutral exterior Gauss flux "+k,".4e")
    put("tracefrac",neutral["integrated_force"],path,"integrated spatial trace / mass",".4e")
    put("fineproduct",abs(neutral["product_minus_one"][-1]),path,"absolute 1025-node collocation product residual",".2e")
    write(ROOT/"NUMBER_PROVENANCE.json",values)
    (ROOT/"numbers.tex").write_text("".join(r"\expandafter\def\csname num"+k+r"\endcsname{"+v["tex"]+"}\n" for k,v in values.items()))
if __name__=="__main__":main()
