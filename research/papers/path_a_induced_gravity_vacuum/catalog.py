"""Emit claim, equation and lexical parameter catalogs from the shipped texts."""
import json
import re
from common import ROOT, STAGES, guard, read, require, sha, write
def main():
    guard()
    catalog=read(ROOT/"catalog_inputs.json")
    eq={}
    for name in ("manuscript.tex","appendices.tex"):
        source=(ROOT/name).read_text()
        for m in re.finditer(r'\\begin\{(equation|align)\}(.*?)\\end\{\1\}',source,re.S):
            for row in m[2].split(r"\\"):
                ids=re.findall(r'\\label\{([^}]+)\}',row)
                for label in ids:
                    require(label not in eq,label)
                    eq[label]=dict(source=name,line=1+source[:m.start()].count("\n"),tex=row.strip())
    write(ROOT/"EQUATIONS.json",eq)
    base=ROOT/"evidence/P5/ledger.json"
    text=base.read_text();original=read(base)
    body=text.split('"rows": [',1)[1].rsplit("\n  ]",1)[0]
    newrows=[];claims=[]
    bindings=read(ROOT/"paired_claims.json")
    outputs=read(ROOT/"calculations/paired.json")["expressions"]
    summaries=read(ROOT/"calculations/bounds.json")["counts"]
    for row in catalog:
        records=[dict(path=p,sha256=sha(ROOT/p)) for p in row["sources"]]
        checks=bindings.get(row["id"].removeprefix("P6-Path-A-"),[])
        for dest,names in [("paired",outputs),("bounds",summaries)]:
            ids=[k for k in checks if k in names]
            if ids:
                src="calculations/"+dest+".json"
                scope=("Six angular integrals and six density dimensions; the 300 tensor differences are in A1 tensor_compare.json." if row["id"].endswith("two-routes") else "Exact comparison of the named expressions or saved certificate counts.")
                records.append(dict(path=src,sha256=sha(ROOT/src),objects=ids,scope=scope))
        require(all(k in eq for k in row["equations"]),row["id"])
        claims.append(dict(id=row["id"],module=row["module"],classification=row["class"],claim=row["claim"],
          premises=row["premise"],evidence=records,equations=row["equations"],independent_test=row["test"],parent_obligation=row["parent"]))
        newrows.append(dict(id=row["id"],paper="Paper 6",**{"class":row["class"]},premise=row["premise"],
          consequence=row["claim"],independent_test=row["test"],calibrated_to=row["calibrated_to"],
          out_of_sample=row["out_of_sample"],claim=row["id"]))
    meta=dict(schema_version=4,scope="Papers 1 through 6. New rows state scoped results and continuing obligations.",
        class_scope=original["class_scope"],class_definitions=original["class_definitions"],inherited_row_count=len(original["rows"]),
        inherited_source_sha256=sha(base),inherited_commit=STAGES["P5"])
    head=json.dumps(meta,indent=2,ensure_ascii=False)[:-2]
    tail=json.dumps(newrows,indent=2,ensure_ascii=False).splitlines()[1:-1]
    (ROOT/"PARAMETER_LEDGER.json").write_text(head+',\n  "rows": ['+body+",\n"+"\n".join("  "+s for s in tail)+"\n  ]\n}\n")
    write(ROOT/"CLAIM_EVIDENCE.json",claims)
    (ROOT/"CLAIM_EVIDENCE.md").write_text("# Claim and evidence catalog\n\n"+"\n".join(
      "## "+r["id"]+"\n\n"+r["claim"]+"\n\n"+r["premises"]+"\n\nIndependent test — "+r["independent_test"]+"\n\n"+
      " · ".join("["+f["path"]+"]("+f["path"]+")"+(" — "+f["scope"]+" ("+", ".join(f["objects"])+")" if "scope" in f else "") for f in r["evidence"])+"\n" for r in claims))
if __name__=="__main__":
    main()

