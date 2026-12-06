"""Content authentication, physical cross-checks and reproducibility controls."""
import ast,hashlib,json,re,subprocess,sys
from common import ROOT,BASE,PINS,guard,read,sha,write,require
from inventory import members
from tables import rows

def hashes():
    index=read(ROOT/"OUTPUT_HASHES.json")["sha256"]
    require(sorted(index)==members(),"hash membership")
    for path,digest in index.items():require(sha(ROOT/path)==digest,path)
    return len(index)

def main():
    guard()
    if sys.argv[1:]==["--hashes"]:
        print("Verified indexed files",hashes());return
    checks={}
    def check(name,value):
        require(name not in checks,"duplicate check name")
        checks[name]=bool(value)
    src=read(ROOT/"SOURCE_MANIFEST.json")
    check("immutable baseline",src["baseline"]==BASE and src["stages"]==PINS)
    check("Round 1 verbatim identity",sha(ROOT/"reviews/ROUND1_VERBATIM.md")=="02235c1ebcaf935b7abeaa2fc99c0f2d139179fbf1d909322801995d7a7c1b68")
    check("Round 2 verbatim identity",sha(ROOT/"reviews/ROUND2_VERBATIM.md")=="a3b6c327e2229b8fccfeeca3b0ed95a8cecacfcf7aef8924d5c142ece5dc5537")
    check("review and disposition shipped",all((ROOT/"reviews"/name).is_file() for name in ("ROUND1_VERBATIM.md","ROUND1_DISPOSITION.md","ROUND2_VERBATIM.md","ROUND2_DISPOSITION.md")))
    source_commits=set(PINS.values())|{BASE}
    for rec in src["files"]:
        path=ROOT/rec["path"];data=path.read_bytes()
        check("pinned bytes "+rec["path"],rec["commit"] in source_commits and rec["sha256"]==sha(path) and hashlib.sha1(b"blob "+str(len(data)).encode()+b"\0"+data).hexdigest()==rec["git_blob"])
    for stage,key in (("A2","artifacts"),("A3b","scientificArtifacts")):
        path=ROOT/"evidence"/stage/"manifest.json";ds=read(path)
        check("sealed stage "+stage,sha(path)==path.with_suffix(".sha256").read_text().split()[0])
        entries={r["path"]:r["sha256"] for r in ds[key]}
        for rec in src["files"]:
            if rec["path"].startswith("evidence/"+stage+"/") and rec["path"].endswith(".jsonl"):
                check("sealed row source "+rec["path"],entries.get(rec["source"])==rec["sha256"])
    check("defect source identity",sha(ROOT/"evidence/neutral_up.json.gz")=="3ae4007f61a9b25e2c18a1016233391a8090ab5f47462cb0f67544586a41ee86")
    parent=ROOT/"evidence/parent_ledger.json";ledger=read(ROOT/"PARAMETER_LEDGER.json")
    old=parent.read_bytes().split(b'"rows": [',1)[1].rsplit(b'\n  ]',1)[0]
    new=(ROOT/"PARAMETER_LEDGER.json").read_bytes().split(b'"rows": [',1)[1]
    check("87 lexical rows",new.startswith(old+b",\n") and len(read(parent)["rows"])==ledger["inherited_row_count"]==87 and ledger["inherited_source_sha256"]==sha(parent) and ledger["class_scope"]==read(parent)["class_scope"])
    for row in ledger["rows"][87:]:
        check("claim "+row["id"],row["id"].startswith("P6B-") and row["class"] in ledger["class_definitions"] and row["independent_test"]!=row["out_of_sample"] and row["calibrated_to"] and all(sha(ROOT/s["path"])==s["sha256"] for s in row["evidence"]))
    for k,v in read(ROOT/"NUMBER_PROVENANCE.json").items():check("number "+k,sha(ROOT/v["source"])==v["sha256"])
    txt=(ROOT/"manuscript.tex").read_text()
    check("equation coverage",set(re.findall(r'\\label\{(eq:[^}]+)\}',txt))==set(read(ROOT/"EQUATIONS.json")))
    lits={r["key"] for r in read(ROOT/"LITERATURE_VERIFICATION.json")["references"]}
    cites={k for ks in re.findall(r'\\cite\{([^}]+)\}',txt) for k in ks.split(",")}
    check("ten verified references",len(cites)==10 and cites==lits==set(re.findall(r'@article\{(\w+),',(ROOT/"references.bib").read_text())))
    printable=subprocess.check_output(["pdftotext","-layout",str(ROOT/"manuscript.pdf"),"-"],text=True)
    check("standalone manuscript terminology",not re.search(r"\bStage\s+[AB]\d",printable,re.I))
    pair=read(ROOT/"results/paired.json")
    check("paired constructions",pair["objects"]==len(read(ROOT/"results/sympy.json"))==len(read(ROOT/"results/wolfram.json")["objects"]) and pair["dimensions"]==24 and set(pair["ablations"])=={"ablate_flux","ablate_vacuum","ablate_scale","ablate_dimension","ablate_power3","ablate_power4"} and len(pair["controls"])==3)
    check("accepted kernel",pair["kernel_messages"]==pair["marker_lines"]==0 and b"::" not in (ROOT/"results/wolfram.json").read_bytes())
    data=rows("results/scan.jsonl")
    check("paired grid density",len(data)==len({(r["eta"],r["n"]) for r in data}) and all(sum(r["n"]==n for r in data)>=49 for n in (3,4)))
    for row in data:
        a,b=row["coarse"],row["fine"]
        check(f"boundary {row['n']} {row['eta']}",a["crunch"]==b["crunch"] and 0<b["lo"]<=row["root"]<=b["hi"] and b["hi"]/b["lo"]-1<=3.01e-9 and row["relative_change"]<1e-6 and b["mantissa"] in (64,113))
    for n,path in ((3,"dust"),(4,"rad")):
        for oldrow in (r for r in rows("evidence/A3b/bath_budget_"+path+".jsonl") if r["object"]=="critical"):
            v=next(r for r in data if (r["n"],r["eta"])==(n,oldrow["eta"]))
            check(f"inherited boundary {n} {v['eta']}",oldrow["bracket"][0]<=v["root"]<=oldrow["bracket"][1] and all((d=="big_crunch")==v["fine"]["crunch"] for d in oldrow["final_domains"]))
    for row in read(ROOT/"results/ridge.json"):
        check(f"inverse ridge {row['n']} {row['f']}",not row["center_positive"] and row["left"][1]<row["limiting_rate"]<row["right"][0] and all(0<row[s][1]-row[s][0]<=2.01e-12 for s in ("left","right")))
    rr=read(ROOT/"results/radial.json")
    check("Gaussian equality",rr["truncated_gaussian"]["gamma"]["values"]==[0,0,0] and rr["truncated_gaussian"]["integrated_force"]==0)
    for k,r in rr.items():
        check("BVP endpoints "+k,max(abs(x) for x in r["gamma"]["values"])<2.3e-5 and r["max_residual"]<=1.001e-11)
        ref=next(v for v in rows("evidence/A3b/static.jsonl") if v.get("source")==k and v["object"]=="source")
        check("hydrostatic "+k,abs(r["central_radiation"]/ref["radiation_center_over_edge_minus_one"]-1)<1e-8)
    d=rr["bound_neutral"]
    q=d["quadrature"]
    check("neutral Gauss orders and knot intervals",q["orders"]==[8,16] and q["intervals"]==1599)
    check("neutral mass and trace Gauss convergence",abs(q["mass_difference_over_mass"])<1e-16 and abs(q["relative_trace_difference"])<1e-16)
    check("binary64 stress evaluator agrees on mass scale",all(abs(x-d["integrated_force"])<2e-16 for x in q["binary64_trace_ratios"]))
    check("cross-order per-knot quadrature product",abs(d["exterior_quadrature"]["product_minus_one"])<1e-14)
    check("neutral independent active mass integral",abs(d["exterior_quadrature"]["force"]-d["trace"]/d["energy"])<1e-25)
    old=sorted((v["value"] for v in rows("evidence/A2/sources.jsonl") if v["object"]=="bound_neutral"),key=lambda v:v["grid"])
    for i,v in enumerate(old):
        check("archived endpoint and force normalization "+str(v["grid"]),d["gamma"]["values"][i]==v["exterior_gamma_minus_one"] and abs((1+d["force"]["values"][i])*d["energy"]*1e-8-v["exterior_Geff_over_G"]*v["E_scaled"])<=3e-22)
    for field in ("gamma","force"):
        r=rr["bound_neutral"][field];a,b,c=r["values"]
        check("empirical Aitken "+field,abs(r["limit"]-(c+(c-b)**2/(b-a-(c-b))))<1e-25)
    diag=read(ROOT/"validation/TYPESET_CHECK.json")
    check("final typesetting",diag["final_pass"] and not diag["latex_diagnostics"] and not diag["bibtex_diagnostics"])
    for d in read(ROOT/"VISUAL_REVIEW.json")["documents"]:
        for p in [d["pdf"],*d["pages"]]:check("inspected "+p["path"],sha(ROOT/p["path"])==p["sha256"])
        if d["pdf"]["path"].startswith("figures/"):
            raw=subprocess.check_output(["pdfimages","-list",str(ROOT/d["pdf"]["path"])],text=True)
            check("vector "+d["pdf"]["path"],not re.search(r'^\s*\d+\s+\d+\s+image',raw,re.M))
    scripts=sorted([*ROOT.glob("*.py"),*(ROOT/"scripts").glob("*.py")])
    for p in scripts:check("syntax and assertions "+p.name,not any(isinstance(n,ast.Assert) for n in ast.walk(ast.parse(p.read_bytes()))))
    failures=[k for k,v in checks.items() if not v]
    write(ROOT/"validation/VALIDATION.json",dict(total=len(checks),failures=failures,checks=checks,python_files=len(scripts),inherited=87,new_rows=len(ledger["rows"])-87))
    require(not failures,failures)
if __name__=="__main__":main()
