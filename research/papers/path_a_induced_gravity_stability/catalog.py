"""Append the focused deductions while retaining the lexical Paper 5 row block."""
import json
import re
from common import ROOT,guard,read,write,sha
def main():
    guard()
    parent=ROOT/"evidence/P5/ledger.json";prior=read(parent)
    literal=parent.read_text().split('"rows": [',1)[1].rsplit('\n  ]',1)[0]
    catalog=[]
    for tag,kind,premise,consequence,calibration,test,external,paths in read(ROOT/"claim_inputs.json"):
        catalog.append(dict(id="P6A-"+tag,paper="Paper 6A",**{"class":kind},premise=premise,consequence=consequence,calibrated_to=calibration,independent_test=test,out_of_sample=external,evidence=[dict(path=p,sha256=sha(ROOT/p)) for p in paths.split()]))
    write(ROOT/"CLAIM_EVIDENCE.json",catalog)
    (ROOT/"CLAIM_EVIDENCE.md").write_text("# Claims and evidence\n\n"+"\n\n".join("**"+r["id"]+"** "+r["consequence"]+" "+" · ".join("["+s["path"]+"]("+s["path"]+")" for s in r["evidence"]) for r in catalog)+"\n")
    meta=dict(schema_version=4,scope="Paper 5 ledger and focused Paper 6A deductions",class_scope=prior["class_scope"],class_definitions=prior["class_definitions"],inherited_row_count=len(prior["rows"]),inherited_source_sha256=sha(parent),inherited_commit="4a771f08a8b25e5ca34afe72d04b162351464671")
    tail=json.dumps(catalog,indent=2,ensure_ascii=False).splitlines()[1:-1]
    (ROOT/"PARAMETER_LEDGER.json").write_text(json.dumps(meta,indent=2,ensure_ascii=False)[:-2]+',\n  "rows": ['+literal+',\n'+'\n'.join('  '+line for line in tail)+'\n  ]\n}\n')
    eq={}
    for f in ("manuscript.tex","appendices.tex"):
        for m in re.finditer(r'\\begin\{equation\}\\label\{([^}]+)\}(.*?)\\end\{equation\}',(ROOT/f).read_text(),re.S):
            eq[m[1]]=dict(source=f,tex=m[2].strip())
    write(ROOT/"EQUATIONS.json",eq)
if __name__=="__main__":main()
