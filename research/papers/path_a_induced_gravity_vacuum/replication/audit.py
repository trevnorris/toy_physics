"""Offline source, recipe, equation and input audit. No archived calculation is executed."""
import argparse
import ast
import hashlib
import json
from pathlib import Path
import re
import sys
import tempfile
from recipes import RECIPES, TOOLS
from reader import Library
from support import HERE, PAPER, guard, read, require, write

def audit():
    guard()
    lib=Library()
    counts=dict(python=0,wolfram=0,inputs=0,recipes=0,local_imports=0)
    for script in sorted(HERE.glob("*.py")):
        require(not any(isinstance(node,ast.Assert) for node in ast.walk(ast.parse(script.read_bytes()))),script.name+" assertion")
    external=set()
    for path,row in lib.records.items():
        lib.authenticate(path)
        if row.get("git_link"):
            key=Path(row["git_link"]).name
            m=re.fullmatch(r"MD5E-s(\d+)--([0-9a-f]{32})(?:\..+)?",key)
            require(m and int(m[1])==row["bytes"] and hashlib.md5(lib.file(path).read_bytes()).hexdigest()==m[2],path)
        if path.endswith(".py"):
            counts["python"]+=1
            raw=lib.file(path).read_bytes()
            tree=ast.parse(raw);compile(tree,path,"exec")
            require(not any(isinstance(n,ast.Assert) for n in ast.walk(tree)),path+" assertion")
            deps=set()
            for n in ast.walk(tree):
                if isinstance(n,ast.ImportFrom):deps.add((n.module or "").split(".")[0])
                elif isinstance(n,ast.Import):deps.update(a.name.split(".")[0] for a in n.names)
            needed={TOOLS+d+".py" for d in deps if d.startswith(("path_a_stage","paper4_stage"))}
            require(needed==set(row["local_imports"]) and needed<=set(lib.records),path+" imports")
            counts["local_imports"]+=len(needed)
            external.update(d for d in deps if d not in sys.stdlib_module_names and TOOLS+d+".py" not in needed)
        elif path.endswith(".wl"):
            counts["wolfram"]+=1
        else:counts["inputs"]+=1
    require(external<={"flint","sympy","numpy","scipy","mpmath"},"undocumented imports "+str(external))
    required=set()
    for name,row in RECIPES.items():
        order,files=lib.plan(name);required.update(files)
        available=set(files)
        for step in order:
            cmd=RECIPES[step]
            for arg in cmd["args"]:
                if "/" in arg and not re.fullmatch(r"-?\d+/\d+",arg):
                    # Positional input directories contain operands; outputs are created afresh.
                    require(arg==cmd["output"] or arg in available or any(f.startswith(arg+"/") for f in available),step+" missing "+arg)
            require(cmd["output"] not in available,"overwrites an input "+step)
            available.add(cmd["output"])
        counts["recipes"]+=1
    require(required==set(lib.records),"orphan or missing library member")
    require({p.relative_to(HERE).as_posix() for p in (HERE/"originals").rglob("*") if p.is_file()}==
            {r["location"].removeprefix("replication/") for r in lib.records.values() if r["location"].startswith("replication/")},"source tree membership")
    guide=read(HERE/"GUIDE.json")
    equations=read(PAPER/"EQUATIONS.json");claims=read(PAPER/"CLAIM_EVIDENCE.json")
    require(set(equations)==set(guide["equations"]),"equation map")
    require({r["id"].removeprefix("P6-Path-A-") for r in claims}==set(guide["claims"]),"claim map")
    for claim in claims:
        listed=guide["claims"][claim["id"].removeprefix("P6-Path-A-")]
        require(bool(listed)==(claim["classification"]!="open_obligation"),claim["id"])
    for group,entries in guide.items():
        for key,recipes in entries.items():
            require(set(recipes)<=set(RECIPES) and (group!="equations" or bool(recipes)),key)
    # Exercise materialization outside the checkout once, without importing source modules.
    with tempfile.TemporaryDirectory(prefix="paper6-recipes-") as temp:
        work=Path(temp)/"workspace";tasks=lib.materialize(work,list(RECIPES))
        require(len(tasks)==len(RECIPES) and all((work/p).is_file() for p in required),"fresh workspace")
    return dict(baseline=read(HERE/"SOURCES.json")["baseline"],**counts,equations=len(equations),claims=len(claims),
           open_obligations=sum(r["classification"]=="open_obligation" for r in claims),packages=sorted(external),
           original_producers_executed_by_audit=0)

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument("output",type=Path)
    args=parser.parse_args();write(args.output,audit())
