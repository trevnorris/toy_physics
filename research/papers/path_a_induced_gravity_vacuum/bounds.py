"""Read sealed interval operands; compare two independent certificate summaries."""
import json
import subprocess
from collections import Counter
from fractions import Fraction
from common import ROOT, guard, read, require, rows, write
from paired import diagnostics
def ball(s):
    pair=s.strip("[] ").split("+/-")
    center=Fraction(pair[0].strip() or "0")
    radius=Fraction(pair[1].strip()) if len(pair)==2 else 0
    return center-radius,center+radius
def main():
    guard()
    sharp=read(ROOT/"evidence/A1/sharp_all_domains.json")
    positive=sum(Fraction(v["margin"][0])>0 for k,v in sharp.items() if k.endswith("_uniform_bounds"))
    glob=[c for r in rows("A3a","composite_global") if Fraction(r["case"]["r"])==Fraction(1,20) for c in r["channels"]]
    bounded=sum(c["euclidean"]==c["upper"]==0 and ball(c["rouche_fraction"])[1]<1 and
                -1<ball(c["winding"])[0]<=0<=ball(c["winding"])[1]<1 for c in glob)
    pt=[r for r in rows("A3a","measure") if r.get("case",{}).get("group")=="PT"]
    groups={}
    for r in pt:
        key=r["case"]["nu"],r["case"]["L"]
        groups.setdefault(key,[]).append(r["R200"])
    same=sum(len(v)==2 and v[0]==v[1] for v in groups.values())
    shift=[r for r in rows("A3b","measure") if r.get("case",{}).get("model")=="F2a1" and r["event"]=="Tobs"]
    phase=[r for r in rows("A3b","measure") if r.get("case",{}).get("model")=="F2a2"]
    signs={(r["n"],r["eta"],r["f"]):r["nonnegative"] for r in rows("A3b","signs") if r["object"]=="sign_certificate"}
    negative=[r for r in rows("A3b","measure") if r["object"]=="F1_case" and r["case"]["delta"]==-0.5]
    agreement=sum(signs[(round(3*(1+r["case"]["w"])),r["case"]["rate"],r["case"]["f"])]==r["nonnegative_lifetime"] for r in negative)
    counts=dict(sharp=positive,global_channels=bounded,well_pairs=same,unit_slope=sum(r["dH_inf2_dD"]==1 for r in shift),
        phase_turns=sum(r["event"]=="turnaround" for r in phase),negative_sign_agreement=agreement,
        positive_bath=sum(signs.values()),trace_gap=sum(r.get("coefficient_sign")=="-1" and Fraction(r["upper_bound"])<0 for r in rows("A3a","trace_bound") if "upper_bound" in r))
    write(ROOT/"calculations/bounds_python.json",counts)
    p=subprocess.run(["wolframscript","-file",str(ROOT/"bounds.wl")],cwd=ROOT,capture_output=True,text=True)
    for key,data in [("stdout",p.stdout),("stderr",p.stderr)]:
        (ROOT/f"calculations/bounds.{key}").write_text(data)
    require(p.returncode==0,"certificate kernel exit")
    w=read(ROOT/"calculations/bounds_wolfram.json")
    diagnostics(p.stdout,p.stderr,w)
    require(w["counts"]==counts,(w["counts"],counts))
    require(positive==len([k for k in sharp if k.endswith("_assessment")]) and
        len(glob)==bounded==12 and len(groups)==same==9 and len(shift)==counts["unit_slope"] and
        len(phase)==counts["phase_turns"] and len(negative)==len(signs)==agreement,"incomplete certificates")
    write(ROOT/"calculations/bounds.json",dict(counts=counts,kernel_messages=0,diagnostic_lines=0))
if __name__=="__main__":
    main()

