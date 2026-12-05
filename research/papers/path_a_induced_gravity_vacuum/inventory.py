"""Include only publication inputs, products, and the evidence specified by their indexes."""
from common import ROOT, read, require

def product_names():
    root_names="numbers.tex BENCHMARKS.json NUMBER_PROVENANCE.json CLAIM_EVIDENCE.json CLAIM_EVIDENCE.md EQUATIONS.json PARAMETER_LEDGER.json manuscript.pdf VISUAL_REVIEW.json".split()
    roots=[ROOT/p for p in root_names]
    for folder,suffix in [("calculations",".json"),("calculations",".stdout"),("calculations",".stderr"),
                          ("figures",".pdf"),("figures",".json"),("build",".json")]:
        roots.extend(p for p in (ROOT/folder).glob("*"+suffix) if p.is_file())
    roots.extend(ROOT/r["path"] for g in read(ROOT/"VISUAL_REVIEW.json")["documents"] for r in g["pages"])
    roots.extend((ROOT/"visual").glob("spread*.png"))
    roots.extend([ROOT/"validation/VALIDATION.json",ROOT/"validation/TYPESET_CHECK.json"])
    return sorted(p.relative_to(ROOT).as_posix() for p in roots)
def payload_names():
    paths=[p.name for p in ROOT.iterdir() if p.is_file() and p.suffix in {".md",".tex",".bib",".py",".json",".wl",".txt",".pdf"} and p.name not in {"OUTPUT_HASHES.json","PAYLOAD_MANIFEST.json","DISTRIBUTION_INDEX.json"}]
    paths+=[p.relative_to(ROOT).as_posix() for p in (ROOT/"validation/rejected_wolfram").iterdir() if p.is_file()]
    paths+=product_names()
    paths+=[r["path"] for r in read(ROOT/"SOURCE_MANIFEST.json")["files"]]
    paths+=["visual/inspection_notes.json","reviews/ROUND1_VERBATIM.md","reviews/ROUND1_DISPOSITION.md","reviews/ROUND2_VERBATIM.md","reviews/ROUND2_DISPOSITION.md","validation/PREPARATION_HISTORY.json","validation/ENVIRONMENT.json"]
    paths=sorted(set(paths))
    for name in paths:
        p=ROOT/name
        require(p.is_file() and not p.is_symlink() and ".raw.jsonl" not in name,"invalid payload "+name)
    return paths

