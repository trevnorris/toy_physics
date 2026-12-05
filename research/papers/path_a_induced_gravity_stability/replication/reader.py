"""Plan or run a named scientific calculation in a fresh portable workspace."""
import argparse
import ast
import hashlib
import importlib
import json
import os
from pathlib import Path
import runpy
import shutil
import subprocess
import sys
from recipes import RECIPES, PREFIX, TOOLS
from support import HERE, PAPER, digest, guard, read, require, write

class Library:
    def __init__(self):
        self.records={r["source"]:r for r in read(HERE/"SOURCES.json")["files"]}

    def file(self,name):
        r=self.records[name]
        top,rest=r["location"].split("/",1)
        require(top in {"paper","replication"} and ".." not in Path(rest).parts,"unsafe path")
        return (PAPER if top=="paper" else HERE)/rest

    def authenticate(self,name):
        r=self.records[name];path=self.file(name)
        require(path.is_file() and not path.is_symlink() and digest(path)==r["sha256"] and path.stat().st_size==r["bytes"],name)
        blob=r["git_link"].encode() if "git_link" in r else path.read_bytes()
        git_hash=hashlib.sha1(b"blob "+str(len(blob)).encode()+b"\0"+blob).hexdigest()
        require(git_hash==r["git_blob"],"source identity "+name)

    def plan(self,name):
        ordered=[];active=set();files=set()
        def add_file(f):
            if f not in files:
                files.add(f)
                for dep in self.records[f].get("local_imports",[]):
                    add_file(dep)
        def visit(k):
            if k in ordered:return
            require(k not in active,"cyclic recipe "+k);active.add(k)
            row=RECIPES[k]
            for prereq in row["needs"]:visit(prereq)
            for path in [row["source"],*row["inputs"]]:add_file(path)
            active.remove(k);ordered.append(k)
        visit(name)
        return ordered,sorted(files)

    def materialize(self,work,names):
        work.mkdir(parents=True,exist_ok=False)
        tasks=[];files=set()
        for name in names:
            order,inputs=self.plan(name)
            files.update(inputs)
            for k in order:
                if k not in tasks:tasks.append(k)
        for source in sorted(files):
            self.authenticate(source)
            dest=work/source;dest.parent.mkdir(parents=True,exist_ok=True)
            shutil.copyfile(self.file(source),dest)
        for task in tasks:
            (work/RECIPES[task]["output"]).parent.mkdir(parents=True,exist_ok=True)
        (work/"reader-logs").mkdir()
        return tasks

def python_worker(task):
    """Bind only the output writer of legacy A3 data tables to the current guard."""
    row=RECIPES[task];source=Path(row["source"]).resolve()
    sys.path.insert(0,str(source.parent))
    if row["stage"].startswith("A3"):
        module=importlib.import_module(PREFIX[row["stage"]]+"_common")
        class PortableLedger:
            def __init__(self,tag):
                path=Path(row["output"])
                require(path.name==PREFIX[row["stage"]]+"_"+tag+".jsonl","table tag "+tag)
                self.stream=path.open("x")
            def emit(self,kind,**values):
                print(json.dumps({"object":kind,**values},default=str,allow_nan=False),file=self.stream,flush=True)
        module.Ledger=PortableLedger
    sys.argv=[str(source),*row["args"]]
    runpy.run_path(str(source),run_name="__main__")

def execute(work,tasks):
    for name in tasks:
        row=RECIPES[name];logs=work/"reader-logs";wl=row["source"].endswith(".wl")
        command=(["wolframscript","-file",row["source"],*row["args"]] if wl else
                 [sys.executable,"-B",str(HERE/"reader.py"),"worker",name])
        with (logs/(name+".stdout")).open("xb") as out,(logs/(name+".stderr")).open("xb") as err:
            proc=subprocess.run(command,cwd=work,stdout=out,stderr=err)
        require(proc.returncode==0,f"{name} exit {proc.returncode}; see {logs}")
        product=work/row["output"]
        require(product.is_file() and product.stat().st_size>0,"missing result "+name)
        if wl:
            for path in (logs/(name+".stdout"),logs/(name+".stderr"),product):
                with path.open("rb") as stream:
                    require(not any(b"::" in line for line in stream),"Wolfram diagnostic in "+str(path))
        write(logs/(name+".json"),dict(recipe=name,source=Library().records[row["source"]]["sha256"],output=row["output"],sha256=digest(product)))

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    p=parser.add_subparsers(dest="action",required=True)
    p.add_parser("list")
    p.add_parser("run-tensors").add_argument("workspace",type=Path)
    for cmd in ("plan","run","worker"):
        sub=p.add_parser(cmd);sub.add_argument("recipe",choices=sorted(RECIPES))
        if cmd=="run":sub.add_argument("workspace",type=Path)
    args=parser.parse_args()
    if args.action=="list":
        for name,row in RECIPES.items():
            print(row["module"],name,row["source"].rsplit("/",1)[1])
        return
    library=Library()
    if args.action=="run-tensors":
        guard();work=args.workspace.resolve()
        tasks=library.materialize(work,["flat-tensor","flat-tensor-wl"])
        execute(work,tasks)
        subprocess.run([sys.executable,"-B",str(HERE/"derive.py"),"--outputs",str(work),"--json",str(work/"tensor-comparison.json")],check=True)
        print(work/"tensor-comparison.json")
        return
    if args.action=="plan":
        stages,files=library.plan(args.recipe)
        print(json.dumps(dict(sequence=[dict(recipe=k,**RECIPES[k]) for k in stages],inputs=[library.records[k] for k in files]),indent=2))
        return
    guard()
    if args.action=="worker":
        python_worker(args.recipe)
    else:
        work=args.workspace.resolve()
        tasks=library.materialize(work,[args.recipe])
        execute(work,tasks)
        print(work/RECIPES[args.recipe]["output"])
if __name__=="__main__":
    main()
