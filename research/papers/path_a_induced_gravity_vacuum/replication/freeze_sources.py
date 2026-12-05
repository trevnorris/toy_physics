"""Maintainer export. Readers use the deposited bytes without invoking Git."""
import ast
import hashlib
from pathlib import Path
import re
import subprocess
from recipes import RECIPES, PINS, PREFIX, MEAS, TOOLS, PROFILE
from support import HERE, PAPER, read, write, require, guard

def main():
    guard()
    repo=PAPER.parents[2]
    def git(*args):
        return subprocess.check_output(["git",*args],cwd=repo)
    base=PINS["A3b"]
    require(git("rev-parse","HEAD").decode().strip()==base,"publication checkpoint")
    originals={r["source"]:r for r in read(PAPER/"SOURCE_MANIFEST.json")["files"]}
    records={}
    def freeze(path,commit):
        if path in records:
            return records[path]
        require((path.startswith(TOOLS) or path.startswith(MEAS)) and not path.endswith(".raw.jsonl") and
                Path(path).suffix in {".wl",".py",".json",".jsonl",".gz"},"source type "+path)
        coords=git("ls-tree",commit,"--",path).decode().split()
        require(len(coords)==4 and coords[-1]==path,"missing pinned source "+path)
        mode,kind,blob=coords[:3]
        require(kind=="blob" and blob==git("rev-parse",base+":"+path).decode().strip(),"checkpoint mismatch "+path)
        raw=git("cat-file","blob",blob)
        r=dict(source=path,commit=commit,git_blob=blob,mode=mode)
        if mode=="120000":
            link=raw.decode();key=Path(link).name;match=re.fullmatch(r"MD5E-s(\d+)--([a-f\d]{32})(?:\..+)?",key)
            require(match is not None,key)
            raw=(repo/path).read_bytes()
            require(len(raw)==int(match[1]) and hashlib.md5(raw).hexdigest()==match[2],"annex "+path)
            r["git_link"]=link
        hashed=hashlib.sha256(raw).hexdigest()
        if path in originals:
            require(originals[path]["sha256"]==hashed,path)
            location="paper/"+originals[path]["path"]
        else:
            location="replication/originals/"+path
            dest=HERE/"originals"/path
            dest.parent.mkdir(parents=True,exist_ok=True);dest.write_bytes(raw)
        r.update(location=location,sha256=hashed,bytes=len(raw));records[path]=r
        if path.endswith(".py"):
            mods=set()
            for node in ast.walk(ast.parse(raw)):
                if isinstance(node,ast.ImportFrom):
                    mods.add(node.module or "")
                elif isinstance(node,ast.Import):
                    mods.update(alias.name for alias in node.names)
            deps=[]
            for mod in sorted(m for m in mods if m.startswith(("path_a_stage","paper4_stage"))):
                target=TOOLS+mod+".py"
                deps.append(target);freeze(target,which(target))
            r["local_imports"]=deps
        return r
    def which(path):
        if path==PROFILE:return "4a771f08a8b25e5ca34afe72d04b162351464671"
        return next((PINS[stage] for stage,prefix in PREFIX.items() if prefix in path),PINS["A1"])
    for row in RECIPES.values():
        for path in [row["source"],*row["inputs"]]:
            freeze(path,which(path))
    write(HERE/"SOURCES.json",dict(baseline=base,files=[records[k] for k in sorted(records)]))
if __name__=="__main__":
    main()
