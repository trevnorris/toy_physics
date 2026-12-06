"""Append the focused deductions while retaining the lexical Paper 6A row block."""
import json
import re
from common import ROOT,guard,read,write,sha
def main():
    guard()
    parent=ROOT/"evidence/parent_ledger.json";prior=read(parent)
    literal=parent.read_text().split('"rows": [',1)[1].rsplit('\n  ]',1)[0]
    catalog=[]
    for tag,kind,premise,consequence,calibration,test,external,paths in read(ROOT/"claim_inputs.json"):
        catalog.append(dict(id="P6B-"+tag,paper="Paper 6B",**{"class":kind},premise=premise,consequence=consequence,calibrated_to=calibration,independent_test=test,out_of_sample=external,evidence=[dict(path=p,sha256=sha(ROOT/p)) for p in paths.split()]))
    for row in catalog:
        if row["class"] == "open_obligation":
            row["evidence_role"] = ("Scope and proposed tests in Conclusions; these predictions remain uncomputed."
                                    if row["evidence"][0]["path"] == "manuscript.tex" else
                                    "Inherited program status; these tests remain unperformed.")
    write(ROOT/"CLAIM_EVIDENCE.json",catalog)
    (ROOT/"CLAIM_EVIDENCE.md").write_text("# Claims and evidence\n\n"+"\n\n".join("**"+r["id"]+"** "+r["consequence"]+" "+r.get("evidence_role","")+" "+" · ".join("["+s["path"]+"]("+s["path"]+")" for s in r["evidence"]) for r in catalog)+"\n")
    meta=dict(schema_version=4,scope="Paper 6A ledger and focused Paper 6B deductions",class_scope=prior["class_scope"],class_definitions=prior["class_definitions"],inherited_row_count=len(prior["rows"]),inherited_source_sha256=sha(parent),inherited_commit="b296c8260e5b27d7c8956d614fff0b1f3e82facb")
    tail=json.dumps(catalog,indent=2,ensure_ascii=False).splitlines()[1:-1]
    (ROOT/"PARAMETER_LEDGER.json").write_text(json.dumps(meta,indent=2,ensure_ascii=False)[:-2]+',\n  "rows": ['+literal+',\n'+'\n'.join('  '+line for line in tail)+'\n  ]\n}\n')
    eq={}
    for f in ("manuscript.tex",):
        for m in re.finditer(r'\\begin\{equation\}\\label\{([^}]+)\}(.*?)\\end\{equation\}',(ROOT/f).read_text(),re.S):
            eq[m[1]]=dict(source=f,tex=m[2].strip())
    write(ROOT/"EQUATIONS.json",eq)
if __name__=="__main__":main()
