"""The scientific payload excludes transient logs, deployment records and its own digest."""
from common import ROOT,require
def products():
    fixed=["numbers.tex","NUMBER_PROVENANCE.json","CLAIM_EVIDENCE.json","CLAIM_EVIDENCE.md","EQUATIONS.json","PARAMETER_LEDGER.json","manuscript.pdf","VISUAL_REVIEW.json","validation/VALIDATION.json","validation/TYPESET_CHECK.json","build/BUILD_RESULT.json"]
    extra=[p for d in ("results","figures","visual") for p in (ROOT/d).glob("*") if p.is_file() and p.name!="inspection_notes.json"]
    return sorted(fixed+[p.relative_to(ROOT).as_posix() for p in extra])
def members():
    roots=[p.name for p in ROOT.iterdir() if p.is_file() and p.suffix in {".cpp",".hpp",".bib",".md",".wl",".tex",".py",".json",".txt",".pdf"} and p.name!="OUTPUT_HASHES.json"]
    support=[p.relative_to(ROOT).as_posix() for d in ("evidence","lib","replication","scripts","reviews") for p in (ROOT/d).rglob("*") if p.is_file() and "__pycache__" not in p.parts]
    names=sorted(set(roots+support+products()+["visual/inspection_notes.json","validation/ENVIRONMENT.json"]))
    for n in names:
        p=ROOT/n
        require(p.is_file() and not p.is_symlink() and not p.name.endswith((".log",".blg",".zip",".aux",".raw.jsonl",".pyc")),n)
    return names
