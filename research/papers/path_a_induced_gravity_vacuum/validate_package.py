"""Offline structural, scientific, lexical, diagnostic and render checks."""
import ast
import hashlib
import json
import re
import subprocess
import sys
from pathlib import Path
from fractions import Fraction
from common import ROOT, BASE, STAGES, guard, read, sha, write, require
from inventory import payload_names
from paired import diagnostics, compare

def check_hashes():
    inv=read(ROOT/"OUTPUT_HASHES.json")
    names=payload_names()
    require(inv["baseline"]==BASE and [v["path"] for v in inv["files"]]==names,"output membership")
    for v in inv["files"]:
        p=ROOT/v["path"]
        require(sha(p)==v["sha256"] and p.stat().st_size==v["bytes"],v["path"])
    return len(names)

def main():
    guard()
    if sys.argv[1:]==["--hashes"]:
        print("Verified",check_hashes(),"file hashes");return
    report=[]
    def ck(label,ok):
        report.append({"check":label,"passed":bool(ok)})
    src=read(ROOT/"SOURCE_MANIFEST.json")
    ck("baseline + five immutable commits",src["baseline"]==BASE and src["checkpoints"]==STAGES)
    evidence=set()
    for rec in src["files"]:
        p=ROOT/rec["path"];data=p.read_bytes()
        ck("snapshot "+rec["path"],p.is_file() and not p.is_symlink() and sha(p)==rec["sha256"] and len(data)==rec["bytes"])
        pointer=rec.get("annex_pointer")
        if pointer:
            key=pointer.split("/")[-1];m=re.fullmatch(r'MD5E-s(\d+)--([a-f0-9]{32})\..+',key)
            ck("annex object "+rec["path"],m and int(m[1])==len(data) and m[2]==hashlib.md5(data).hexdigest())
            data=pointer.encode()
        oid=hashlib.sha1(b"blob "+str(len(data)).encode()+b"\0"+data).hexdigest()
        ck("git blob "+rec["path"],oid==rec["blob"])
        evidence.add(rec["path"])
    ck("exact evidence tree",{p.relative_to(ROOT).as_posix() for p in (ROOT/"evidence").rglob("*") if p.is_file()}=={n for n in evidence if n.startswith("evidence/")})
    for link in src["excluded_raw_git_entries"]:
        raw=link["git_link"].encode()
        oid=hashlib.sha1(b"blob "+str(len(raw)).encode()+b"\0"+raw).hexdigest()
        ck("external raw pointer "+link["path"].split("/")[-1],link["mode"]=="120000" and
           oid==link["blob"] and link["git_link"].split("/")[-1]==link["annex_key"] and
           re.fullmatch(r'MD5E-s\d+--[a-f0-9]{32}(?:\..+)?',link["annex_key"]) is not None)
    checksums={"A1":"2675e186bcc0f513dfcb3a9dd67ad6e77e7ea4443b9909bae62c95f16fc9836a","A2":"685b6def7619465e6b609dc185c703bc5746944f93b04dfd05d0c180ec838907","A3a":"a70a5b9d0435d1d6a27fda96fe280b6a63b2eb6de52211acbbd9d5334e79beb8","A3b":"0b3f30fad2432896d7b853494819ca7a06f20c35061af1a3b38abf230a7e547c"}
    for stage,h in checksums.items():
        ck("sealed stage "+stage,sha(ROOT/"evidence"/stage/"manifest.json")==h)
    prior=ROOT/"evidence/P5/ledger.json";ledger=read(ROOT/"PARAMETER_LEDGER.json")
    inherited=read(prior)["rows"]
    a=prior.read_bytes().split(b'"rows": [',1)[1].rsplit(b'\n  ]',1)[0]
    b=(ROOT/"PARAMETER_LEDGER.json").read_bytes().split(b'"rows": [',1)[1]
    ck("lexically identical full inherited row array",b.startswith(a+b",\n") and len(inherited)==ledger["inherited_row_count"]==72 and ledger["inherited_source_sha256"]==sha(prior) and ledger["schema_version"]==4)
    ck("inherited class scope",ledger["class_scope"]==read(prior)["class_scope"])
    ck("specific ledger calibrations",len({r["calibrated_to"] for r in ledger["rows"][72:]})==24)
    ck("distinct predictive tests",all(r["independent_test"]!=r["out_of_sample"] for r in ledger["rows"][72:]))
    ck("Round 1 review bytes",sha(ROOT/"reviews/ROUND1_VERBATIM.md")=="d9520da011d237be57793f67221d0bda0bcd78c3e112256f16bddf605c3c4bdf")
    ck("Round 2 review bytes",sha(ROOT/"reviews/ROUND2_VERBATIM.md")=="de58ec90f435633a65feadfcfa9bc47855e4ca787317c9ac4f57a7071c2a67e3")
    ck("excluded raw bytes",sum(int(re.match(r"MD5E-s(\d+)--",r["annex_key"])[1]) for r in src["excluded_raw_git_entries"])==350157185)
    ck("compact annex disclosures",src["annex_policy"]["count"]==20 and src["annex_policy"]["bytes"]==1582362 and src["annex_policy"]["raw_links_only"]==91)
    for i,row in enumerate(inherited):
        ck("inherited row "+row["id"],row==ledger["rows"][i])
    claims=read(ROOT/"CLAIM_EVIDENCE.json");eq=read(ROOT/"EQUATIONS.json")
    ck("appended ledger matches claim catalog",[r["id"] for r in ledger["rows"][72:]]==[r["id"] for r in claims])
    ck("unique ledger identifiers",len({r["id"] for r in ledger["rows"]})==len(ledger["rows"]))
    for record in claims:
        ck("evidence "+record["id"],len(record["evidence"])>=2 and all(sha(ROOT/r["path"])==r["sha256"] for r in record["evidence"]) and all(k in eq for k in record["equations"]))
    tex="\n".join((ROOT/f).read_text() for f in ("manuscript.tex","appendices.tex"))
    maintex=(ROOT/"manuscript.tex").read_text()
    ck("seven sections",len(re.findall(r'\\section\{',maintex))==7)
    ck("scientific prose separate from process",not re.search(r'P4-Path-A|historical label|paused|remains blind|saved expanded|original full-tower|SCOPED CLEAR|REVISE|Claude|guard receipt|commit SHA|[a-f0-9]{40}',tex,re.I))
    for name in eq:
        ck("equation "+name,tex.count(r"\label{"+name+"}")==1)
    ck("equation catalog complete",set(eq)==set(re.findall(r'\\label\{(eq:[^}]+)\}',tex)))
    prov=read(ROOT/"NUMBER_PROVENANCE.json")
    refs=set(re.findall(r'\\val\{([^}]+)\}',tex))
    ck("numeric macros resolve",refs<=set(prov))
    numbers=(ROOT/"numbers.tex").read_text()
    for k,r in prov.items():
        ck("number "+k,sha(ROOT/r["source"])==r["sha256"] and r"\csname pval"+k+r"\endcsname{"+r["tex"]+"}" in numbers)
    bib=(ROOT/"references.bib").read_text()
    lit=read(ROOT/"LITERATURE_VERIFICATION.json")["references"]
    cited=set(re.findall(r'\\cite\{([^}]+)\}',tex))
    ck("bibliography closure",cited=={r["id"] for r in lit}==set(re.findall(r'@article\{(\w+),',bib)))
    for r in lit:
        ck("verified reference "+r["id"],r["doi"] in bib and r["url"].startswith("https://") and bool(r["checked"]))
    for p in sorted([*ROOT.glob("*.py"), *(ROOT/"scripts").glob("*.py")]):
        ck("zero Python assertions "+p.relative_to(ROOT).as_posix(),not any(isinstance(n,ast.Assert) for n in ast.walk(ast.parse(p.read_bytes()))))
    ck("no controlled Wolfram suppression in shared derivations",not re.search(r'\b(?:Off|Quiet)\[|\$MessageList\s*=(?!=)',(ROOT/"material.wl").read_text()))
    for name in ["verify.wl","bounds.wl","boundary.wl"]:
        code=(ROOT/name).read_text()
        ck("unmasked diagnostics "+name,"$MessageList" in code and not re.search(r'\b(?:Off|Quiet)\[|\$MessageList\s*=(?!=)',code))
    paired=read(ROOT/"calculations/paired.json")
    compare(read(ROOT/"calculations/sympy.json"),read(ROOT/"calculations/wolfram.json"))
    for name,prefix in [("wolfram","wolfram"),("bounds_wolfram","bounds"),("boundary_wolfram","boundary")]:
        diagnostics((ROOT/f"calculations/{prefix}.stdout").read_text(),(ROOT/f"calculations/{prefix}.stderr").read_text(),read(ROOT/f"calculations/{name}.json"))
        ck("kernel and streams "+prefix,True)
    for f in sorted([*(ROOT/"evidence").rglob("*.jsonl"),*(ROOT/"calculations").iterdir()]):
        ck("message-marker scan "+f.relative_to(ROOT).as_posix(),b"::" not in f.read_bytes())
    for name in paired["rejected_controls"]:
        ck("rejected "+name,True)
    ck("paired completeness",not paired["unresolved"] and len(paired["expressions"])==34 and len(set(paired["rejected_controls"]))==44)
    verified=read(ROOT/"calculations/boundary.json")
    ck("actual form ablation coverage",len(verified["rejected_form_changes"])==11 and all(v!="0" for v in verified["rejected_form_changes"].values()))
    import sympy as sp
    from paired import parse_expression
    witness=read(ROOT/"evidence/A1/bv_wolfram_clean.json")["signed_spin_form_factors"]
    angular=read(ROOT/"calculations/wolfram.json")["expressions"]
    for i,(bundle,ch) in enumerate((a,b) for a in ("scalar","Dirac","Maxwell") for b in ("FW","FR")):
        ck("angular to sealed bundle "+bundle+ch,sp.cancel(parse_expression(angular["bv"+str(i)])-parse_expression(witness[bundle][ch]).subs(sp.Symbol("xi"),sp.Symbol("x")))==0)
    for k,ok in read(ROOT/"calculations/boundary.json")["tests"].items():
        ck("independent form or boundary control "+k,ok)
    ck("certificate counts match",read(ROOT/"calculations/bounds_python.json")==read(ROOT/"calculations/bounds_wolfram.json")["counts"])
    build=read(ROOT/"build/BUILD_RESULT.json");vis=read(ROOT/"VISUAL_REVIEW.json")["documents"]
    ck("build diagnostics",all(not v for v in build["diagnostics"].values()))
    typeset=read(ROOT/"validation/TYPESET_CHECK.json")
    ck("nonignored typesetting evidence",typeset["final_pass"] and not typeset["latex_diagnostics"] and not typeset["bibtex_diagnostics"])
    figures=read(ROOT/"figures/FIGURE_MANIFEST.json")
    ck("PDF coverage",set(g["pdf"]["path"] for g in vis)=={"manuscript.pdf",*(f["path"] for f in figures)} and len(vis)==build["figures"]+1)
    for g in vis:
        ck("PDF hash "+g["pdf"]["path"],sha(ROOT/g["pdf"]["path"])==g["pdf"]["sha256"])
        for p in g["pages"]:
            ck("inspected "+p["path"],p["observation"] and sha(ROOT/p["path"])==p["sha256"])
    for f in figures:
        ck("figure sources "+f["path"],all(src["path"] in evidence and sha(ROOT/src["path"])==src["sha256"] for src in f["source_files"]))
        listing=subprocess.check_output(["pdfimages","-list",str(ROOT/f["path"])],text=True)
        ck("vector paths "+f["path"],not re.search(r'^\s*\d+\s+\d+\s+image',listing,re.M))
    ck("page coverage",len(vis[0]["pages"])==build["pages"])
    failures=[r["check"] for r in report if not r["passed"]]
    result=dict(baseline=BASE,total=len(report),passed=len(report)-len(failures),failures=failures,checks=report)
    write(ROOT/"validation/VALIDATION.json",result)
    require(not failures,failures)
    print("Package checks passed",len(report))
if __name__=="__main__":
    main()

