"""Reduce the sealed tables and the fresh exact objects into paper values."""
from decimal import Decimal
from fractions import Fraction
from math import ceil,log2
import sympy as S
from common import ROOT,guard,read,require,rows,sha,write
def main():
    guard()
    data={}
    def put(key,value,path,selector,fmt=""):
        t=format(value,fmt) if fmt else str(value)
        if "e" in t and t.split("e")[-1].lstrip("+-").isdigit():
            m,e=t.split("e");t=m+r"\times10^{"+str(int(e))+"}"
        data[key]=dict(tex=t,value=str(value),source=path,sha256=sha(ROOT/path),selector=selector)
    sym="results/sympy.json";obj=read(ROOT/sym)
    def value(k):return S.sympify(obj[k])
    put("vaclog",float(value("vacuum_log")),sym,"vacuum_log",".5f")
    margins={}
    for n in (2,3):
        for count in (5,4,10):
            k=f"gravity_{count}_{n}"
            put(f"planck{count}n{n}",float(S.sqrt(value(k))),sym,"sqrt("+k+")",".2f")
        for count in (20,50,100):
            k=f"species_scale_{count}_{n}"
            put(f"planck{count}n{n}",float(value(k)),sym,k,".4f")
        k=f"species_crossing_{n}"
        put(f"crossing{n}",float(value(k)),sym,k,".2f")
        k=f"species_first_{n}"
        put(f"first{n}",int(value(k)),sym,k)
        gfile="evidence/A3a/composite_global.jsonl"
        channels=[ch for row in rows("composite_global") if row["case"]["r"]==".05" and row["case"]["n"]==n for ch in row["channels"]]
        require(len(channels)==6 and all(r["upper"]==r["euclidean"]==0 for r in channels),"origin only")
        require(len({r["radius"] for r in channels})==1,"outer radius")
        put("radius"+str(n),channels[0]["radius"],gfile,"common contour for both channels, ratio .05")
        def upper(ch):
            a,b=ch["rouche_fraction"].strip("[]").split(" +/- ")
            return Decimal(a)+Decimal(b)
        v=max(map(upper,channels));put("margin"+str(n),Decimal(ceil(v*1000))/1000,gfile,"largest exterior remainder ratio, rounded upward to 0.001")
        for pop in ("PathB","Mix1","Mix2"):
            name=f"transition_{pop}{n}"
            birth=next(r for r in rows(name) if r["object"]=="bracket" and r["ch"]==0 and r["observable"]=="upper" and r["counts"][0]==0)
            for b in ("lower","upper"):
                f=Fraction(birth[b]);put(pop+str(n)+b,Decimal(f.numerator)/Decimal(f.denominator),"evidence/A3a/"+name+".jsonl","first detected complex spin-two birth, "+b)
    for r in read(ROOT/"results/species_scaling.json"):
        if r["lo"] is not None:
            mid=(Fraction(r["lo"])+Fraction(r["hi"]))/2
            put(f'species{r["Ns"]}n{r["n"]}',float(mid),"results/species_scaling.json","midpoint of first bracket",".3f")
    for row in rows("gap_critical"):
        if row["xi"]=="0":
            put("mass"+str(row["n"]),sum(row["decimal"])/2,"evidence/A3a/gap_critical.jsonl","minimal scalar gap midpoint",".4f")
    measure=rows("measure")
    rr=[r for r in measure if r["object"]=="response"]
    put("inv",max(r["maximum_absolute_cut_bromwich"] for r in rr),"evidence/A3a/measure.jsonl","largest positive-time inversion discrepancy",".4e")
    raw=rows("response_Mix13");last=next(r for r in raw if r["object"]=="static" and r["r"]==1000)
    put("slip",abs(last["gamma"]-1),"evidence/A3a/response_Mix13.jsonl","r=1000, absolute slip",".4e")
    tail=float(value("mix_weight")*value("gravity_4_3")/(6*S.pi*1000**2))
    put("tail",tail,sym,"mix_weight * gravity_4_3 / (6 pi 1000²)",".5e")
    for mass in ("0","0p1","1","10"):
        path="evidence/A1/portal_p2_m"+mass+".json";o=read(ROOT/path)
        vs=[abs(float(o[f"PV_{i}_{2*i}_dps60"]["speed_coefficient"])) for i in (20,40,80,160)]
        for i in (0,2): put("power"+mass+str(i),log2(vs[i+1]/vs[i]),path,"adjacent coefficient ratio at index "+str(i),".2f")
    for tag,path in (("matter","evidence/A1/portal_p1_m0.json"),("photon","evidence/A1/portal_p2_m0p1.json")):
        put(tag,float(read(ROOT/path)["PV_160_320_dps60"]["g_bound_one_loop"]),path,"PV(160,320), 60 digits",".3e" if tag=="matter" else ".4e")
    write(ROOT/"NUMBER_PROVENANCE.json",data)
    (ROOT/"numbers.tex").write_text("".join(r"\expandafter\def\csname num"+k+r"\endcsname{"+v["tex"]+"}\n" for k,v in data.items()))
if __name__=="__main__":main()
