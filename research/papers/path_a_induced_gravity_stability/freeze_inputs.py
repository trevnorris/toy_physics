"""One-time import of named Git blobs; offline rebuilding uses the resulting plain files."""
import hashlib
import json
from pathlib import Path
import re
import subprocess
from common import BASE,PINS,ROOT,guard,require,write

def main():
    guard()
    repo=ROOT.parents[2]
    parent="research/papers/path_a_induced_gravity_vacuum/"
    def git(*args):
        return subprocess.check_output(["git",*args],cwd=repo)
    def blob(path,rev=BASE):
        require("_preregistration_" not in path and ".raw.jsonl" not in path,path)
        return git("show",rev+":"+path)
    def put(path,data):
        out=ROOT/path
        out.parent.mkdir(parents=True,exist_ok=True)
        out.write_bytes(data)
    originals=json.loads(blob(parent+"SOURCE_MANIFEST.json"))
    records=[]
    for row in originals["files"]:
        path=row["path"]
        if not path.startswith(("evidence/A1/","evidence/A3a/","evidence/P5/")) or path.endswith(".md"): continue
        data=blob(parent+path)
        require(hashlib.sha256(data).hexdigest()==row["sha256"],path)
        put(path,data)
        records.append(dict(**row,publication_blob=git("rev-parse",BASE+":"+parent+path).decode().strip()))
    excluded=originals["excluded_raw_git_entries"]
    write(ROOT/"SOURCE_MANIFEST.json",dict(baseline=BASE,checkpoints=PINS,files=records,excluded_raw_git_entries=excluded,
           excluded_bytes=sum(int(re.match(r"MD5E-s(\d+)--",e["annex_key"])[1]) for e in excluded)))
    scope={}
    exec(compile(blob(parent+"replication/recipes.py"),"frozen recipe definitions","exec"),scope)
    recipes={k:v for k,v in scope["RECIPES"].items() if v["stage"] in PINS}
    write(ROOT/"replication/RECIPES.json",recipes)
    records={r["source"]:r for r in json.loads(blob(parent+"replication/SOURCES.json"))["files"]}
    selected={}
    def include(name):
        if name in selected:return
        row=records[name];selected[name]=row
        loc=row["location"]
        if loc.startswith("replication/"):
            data=blob(parent+loc);put(loc,data)
        else:
            data=(ROOT/loc.removeprefix("paper/")).read_bytes()
        require(hashlib.sha256(data).hexdigest()==row["sha256"],loc)
        for dep in row.get("local_imports",[]): include(dep)
    for recipe in recipes.values():
        for name in [recipe["source"],*recipe["inputs"]]: include(name)
    write(ROOT/"replication/SOURCES.json",dict(baseline=BASE,files=[selected[k] for k in sorted(selected)]))
    put("replication/requirements-derivations.txt",blob(parent+"replication/requirements-derivations.txt"))
    for name in ("reader.py","support.py"):
        code=blob(parent+"replication/"+name).decode().replace("paper6-path-a","paper6a-stability")
        if name=="support.py":
            code=re.sub(r"^PAPER=HERE.parent if .*","PAPER=HERE.parent",code,flags=re.M)
        put("replication/"+name,code.encode())
    # Reuse the enclosed complex arithmetic without any job-level driver or Git lookups.
    for name in ("kernel","contour","axis","bank"):
        text=blob("software/stage1_solver/tools/path_a_stage3_a3a_"+name+".py",PINS["A3a"]).decode()
        text=text.replace("from path_a_stage3_a3a_common import SCRATCH, input_modes, terms, beta_weights","from population import terms, beta_weights")
        text=text.replace('sys.path.insert(0,str(SCRATCH/"path_a_stage3_a3a_deps"))','')
        text=text.replace("from path_a_stage3_a3a_common import Ledger,cases,terms,beta_weights","from population import terms, beta_weights")
        text=text.replace("from path_a_stage3_a3a_","from ").split('if __name__=="__main__":')[0]
        put("lib/"+name+".py",text.encode())
if __name__=="__main__":
    main()
