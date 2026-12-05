"""Offline scientific, lexical, visual and source-integrity tests."""
import ast
import hashlib
import json
import re
import sys
import subprocess
from fractions import Fraction as F
from common import BASE,ROOT,PINS,guard,read,write,sha,require
from inventory import members

def hashes():
    index=read(ROOT/"OUTPUT_HASHES.json")
    require(sorted(index["sha256"])==members(),"hash membership")
    for path,digest in index["sha256"].items():require(sha(ROOT/path)==digest,path)
    return len(index["sha256"])

def validate():
    guard()
    if sys.argv[1:]==["--hashes"]:
        print("Verified indexed files",hashes());return
    checks=[]
    def check(k,passed):
        checks.append(dict(name=k,passed=bool(passed)))
    src=read(ROOT/"SOURCE_MANIFEST.json")
    check("immutable source commits",src["baseline"]==BASE and src["checkpoints"]==PINS)
    for r in src["files"]:
        p=ROOT/r["path"];data=p.read_bytes()
        check("publication blob "+r["path"],r["sha256"]==sha(p) and r["publication_blob"]==hashlib.sha1(b"blob "+str(len(data)).encode()+b"\0"+data).hexdigest())
    raw=src["excluded_raw_git_entries"]
    check("annex excluded sizes",len(raw)==91 and sum(int(r["annex_key"].split("--")[0].split("-s")[1]) for r in raw)==src["excluded_bytes"]==350157185)
    for stage,h in (("A1","2675e186bcc0f513dfcb3a9dd67ad6e77e7ea4443b9909bae62c95f16fc9836a"),("A3a","a70a5b9d0435d1d6a27fda96fe280b6a63b2eb6de52211acbbd9d5334e79beb8")):
        check("sealed "+stage,sha(ROOT/"evidence"/stage/"manifest.json")==h)
    ledger=read(ROOT/"PARAMETER_LEDGER.json");prior=ROOT/"evidence/P5/ledger.json"
    old=prior.read_bytes().split(b'"rows": [',1)[1].rsplit(b'\n  ]',1)[0]
    new=(ROOT/"PARAMETER_LEDGER.json").read_bytes().split(b'"rows": [',1)[1]
    check("lexical inheritance",new.startswith(old+b",\n") and ledger["inherited_row_count"]==len(read(prior)["rows"])==72 and ledger["class_scope"]==read(prior)["class_scope"] and ledger["inherited_source_sha256"]==sha(prior)=="bc1763ea278a53c33815bf70954909973d75b6b4031b34484247e2c79b78dc06")
    for row in ledger["rows"][72:]:
        check("claim "+row["id"],row["class"] in ledger["class_definitions"] and row["calibrated_to"] and row["independent_test"]!=row["out_of_sample"] and all(sha(ROOT/r["path"])==r["sha256"] for r in row["evidence"]))
    for name,r in read(ROOT/"NUMBER_PROVENANCE.json").items():
        check("number "+name,sha(ROOT/r["source"])==r["sha256"])
    eq=read(ROOT/"EQUATIONS.json")
    tex=(ROOT/"manuscript.tex").read_text()+(ROOT/"appendices.tex").read_text()
    check("equation closure",set(eq)==set(re.findall(r'\\label\{(eq:[^}]+)\}',tex)))
    citations={k for ks in re.findall(r'\\cite\{([^}]+)\}',tex) for k in ks.split(",")}
    check("bibliography closure",len(citations)==9 and citations=={r["key"] for r in read(ROOT/"LITERATURE_VERIFICATION.json")["references"]}==set(re.findall(r'@article\{(\w+),',(ROOT/"references.bib").read_text())))
    prod=read(ROOT/"results/paired.json")
    from sympy import Rational,pi,sympify
    exact=read(ROOT/"results/sympy.json")
    for order in (2,3):
        heat=sympify(exact[f"ein{order}"])
        first=int(exact[f"species_first_{order}"])
        # At r_comp=1/20 the net Dirac and Maxwell contribution shifts N_s by 1/200.
        def squared(count):
            return 12*pi/(heat*(count-Rational(1,200)))
        check(f"strict neighboring Planck crossing order {order}",
              squared(first)<1<=squared(first-1))
    check("full two-engine comparison",prod["objects"]>=358 and sum(prod["tensor_entries"].values())==300 and prod["nonzero"]==36 and prod["ward_zeros"]==264 and len(prod["form_changes"])==5 and len(prod["controls"])==4)
    check("accepted Wolfram diagnostics",prod["kernel_messages"]==prod["marker_lines"]==0 and not any(b"::" in (ROOT/"results"/p).read_bytes() for p in ("kernel.stdout","kernel.stderr","wolfram.json")))
    probes=[json.loads(l) for l in (ROOT/"results/species_probes.jsonl").read_bytes().splitlines()]
    tables=read(ROOT/"results/species_scaling.json")
    check("species coverage",{(r["Ns"],r["n"]) for r in tables}=={(ns,n) for ns in (4,5,10,20,50,100) for n in (2,3)})
    for r in tables:
        if r["source"]!="species_probes":continue
        counts={F(p["case"]["r"]):p["channels"][0]["upper"] for p in probes if p["case"]["Ns"]==r["Ns"] and p["case"]["n"]==r["n"]}
        check("count grid "+str((r["Ns"],r["n"])),[counts[F(x)] for x in r["grid"]]==r["counts"])
        if r["lo"]:
            a,b=map(F,(r["lo"],r["hi"]))
            check("onset "+str((r["Ns"],r["n"])),0<b-a<=F(1,1000) and counts[a]==0 and counts[b]>0)
        else:check("no detected onset "+str((r["Ns"],r["n"])),max(counts.values())==0)
    vis=read(ROOT/"VISUAL_REVIEW.json")
    for d in vis["documents"]:
        for p in [d["pdf"],*d["pages"]]:check("visual "+p["path"],sha(ROOT/p["path"])==p["sha256"])
        if d["pdf"]["path"].startswith("figures/"):
            listing=subprocess.check_output(["pdfimages","-list",str(ROOT/d["pdf"]["path"])],text=True)
            check("vector "+d["pdf"]["path"],not re.search(r'^\s*\d+\s+\d+\s+image',listing,re.M))
    diag=read(ROOT/"validation/TYPESET_CHECK.json")
    check("final TeX and BibTeX",diag["final_pass"] and not diag["latex_diagnostics"] and not diag["bibtex_diagnostics"])
    sys.path.insert(0,str(ROOT/"replication"))
    from reader import Library,RECIPES
    lib=Library()
    dependencies=set()
    for k in RECIPES:
        order,inputs=lib.plan(k);dependencies.update(inputs)
        check("recipe "+k,order[-1]==k and all(f in lib.records for f in inputs))
    check("replication closure",dependencies==set(lib.records))
    for k in dependencies:lib.authenticate(k)
    python=sorted([*ROOT.glob("*.py"),*(ROOT/"scripts").glob("*.py"),*(ROOT/"lib").glob("*.py"),*(ROOT/"replication").rglob("*.py")])
    for p in python:check("syntax and assertions "+p.relative_to(ROOT).as_posix(),not any(isinstance(a,ast.Assert) for a in ast.walk(ast.parse(p.read_bytes()))))
    failures=[c["name"] for c in checks if not c["passed"]]
    write(ROOT/"validation/VALIDATION.json",dict(total=len(checks),failures=failures,checks=checks,python_files=len(python),replication_sources=len(dependencies),recipes=len(RECIPES)))
    require(not failures,failures)
if __name__=="__main__":validate()
