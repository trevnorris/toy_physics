"""Bind the user-authorized stops and the continuation no-replay audit into the A3a seal."""
import contextlib
import io
import json
from pathlib import Path
import sys
from fractions import Fraction as F
import path_a_stage3_a3a_seal as seal
from path_a_stage3_a3a_common import ROOT,DATA,SCRATCH,PREFIX,sha
from path_a_stage3_a3a_launch import launch

def identity(row):
    if row["object"]=="winding":
        return ("winding",tuple(sorted(row["case"].items())),tuple(row["box"]))
    if row["object"]=="roots":
        return ("roots",tuple(sorted(row["case"].items())),row["R"],row["ch"])
    return None

def prepare():
    final_payload=seal.payload
    first=SCRATCH/(PREFIX+"_preclassification_payload.json")
    seal.payload=first
    try:
        with contextlib.redirect_stdout(io.StringIO()) as audit:
            seal.prepare()
        if audit.getvalue().strip()!=sha(first):raise ValueError("Initial inventory digest")
    finally:
        seal.payload=final_payload
    data=seal.load(first)
    records=seal.load(SCRATCH/(PREFIX+"_stopped_payloads.json"))
    stopped={r["run"] for r in records}
    preservation=[]
    for rec in records:
        path=ROOT/rec["original"];continued=path.with_name(path.stem+"_finish.jsonl")
        if sha(path)!=rec["sha256"] or path.stat().st_size!=rec["bytes"]:
            raise ValueError("Stopped-run payload changed: "+str(path))
        prior={identity(v) for v in seal.lines(path)}-{None}
        new=[i for v in seal.lines(continued) if (i:=identity(v)) is not None]
        if prior.intersection(new) or len(new)!=len(set(new)):
            raise ValueError("Duplicate winding or pole inventory: "+str(continued))
        preservation.append({**rec,"continuation":seal.rel(continued),"additionalRecords":len(new),"overlap":0})
    gap=seal.load(SCRATCH/(PREFIX+"_conformal_stop.json"))
    original=ROOT/gap["original"]
    closed=seal.guards/gap["run"]/"outcome.json"
    if sha(original)!=gap["sha256"] or len(seal.lines(original))!=4 or sha(closed)!=gap["receiptSHA256"]:
        raise ValueError("Partial conformal gap evidence changed")
    measured=next(r for r in seal.lines(DATA/(PREFIX+"_measure.jsonl")) if r["object"]=="case"
        and r["case"]==dict(group="bilayer",xi="1/6",n=2,N=20,eps="0.1"))
    certificates=measured["active_conformal_gap"]["sources"]
    if len(certificates)!=2 or any(not (DATA/p).is_file() for p in certificates):
        raise ValueError("Missing independent active-gap certificates")
    data["conformalGapStop"]={**gap,"independentCertificates":certificates}
    stopped.add(gap["run"])
    data["authorizedStoppedRunIds"]=sorted(stopped)
    data["guardNonzeroExitRunIds"]=data["failedRunIds"]
    data["failedRunIds"]=[r for r in data["failedRunIds"] if r not in stopped]
    data["continuationAudit"]=preservation
    coverage=data["scientificGridCoverage"]
    required=coverage["cases"]==coverage["axes"]==172 and coverage["boxes"]==344 and coverage["zoom_boxes"]==42 and coverage["global_composite"]==42 and not coverage["unresolved"]
    files=seal.lines(DATA/(PREFIX+"_comparison.jsonl"))
    pole=seal.lines(DATA/(PREFIX+"_fem_wolfram.jsonl"))[0]["value"]
    import re
    def exact_wl(x):
        return F(re.sub(r"`[0-9.]*","",x).replace("*^","e"))
    rx,ry=map(exact_wl,pole["z"])
    ref=next(r for r in seal.lines(DATA/(PREFIX+"_census_bilayer2_0p1.jsonl")) if r["object"]=="roots" and r["case"]["N"]==2 and r["case"]["xi"]=="0" and r["R"]==50 and r["ch"]==1)
    x1,x2,y1,y2=map(F,ref["roots"][0]["box"])
    cross=all(v["inside"] for v in files if v["object"] in ("independent_gap","independent_nonreal")) and x1<rx<x2 and y1<ry<y2
    if not required or not cross:raise ValueError("Coverage or independent coordinates incomplete")
    data["independentFEMPole"]={"insideCertifiedBox":bool(x1<rx<x2 and y1<ry<y2),"reference":ref["roots"][0]["box"]}
    data["scientificCalculationsComplete"]=required and cross
    data["stageComplete"]=data["scientificCalculationsComplete"] and data["strictZeroMessageHistory"]
    data["status"]="Requested scientific grids and refinements complete. The literal zero-message history requirement is unmet by one retained Wolfram run."
    data["scientificArtifacts"].append(seal.record(first))
    with final_payload.open("x") as f:json.dump(data,f,indent=2,allow_nan=False);f.write("\n")
    print(sha(final_payload),flush=True)

if __name__=="__main__":
    if sys.argv[1:]==["--prepare"]:prepare()
    elif not sys.argv[1:]:
        launch("seal",[sys.executable,"-B",seal.rel(Path(__file__).resolve()),"--prepare"])
        seal.publish()
    else:raise SystemExit("Invoke without flags for the guarded seal")
