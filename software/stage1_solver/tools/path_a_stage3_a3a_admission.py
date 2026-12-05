"""Dispatch never-started jobs when a pooled worker finishes. Guard remains authoritative."""
import json
import subprocess
import sys
import time
from pathlib import Path
from path_a_stage3_a3a_common import ROOT,PREFIX,SCRATCH,DATA
guards=ROOT/"_scratch/s11c"
tasks=[]
for pin in SCRATCH.glob(PREFIX+"_*_pin.json"):
    name=pin.name[len(PREFIX)+1:-len("_pin.json")]
    folder=guards/(PREFIX+"_"+name)
    if (folder/"invocation.json").exists():continue
    command=json.loads(pin.read_text())["command"]
    if name.startswith("grid_"):
        command=[s.replace(PREFIX+"_census.py",PREFIX+"_fast_census.py") for s in command]
    tasks.append((name,command))
tasks.sort(key=lambda item:(0 if item[0].startswith("axis_") else 1 if "wolfram" in item[0] else 2 if item[0].startswith("grid") else 3,item[0]))
children={}
with (SCRATCH/(PREFIX+"_admission_events.jsonl")).open("x") as log:
    def event(**data):
        print(json.dumps(data),file=log,flush=True)
    while tasks or children:
        for name,(p,handle) in list(children.items()):
            if p.poll() is not None:
                handle.close();event(name=name,exit=p.returncode);del children[name]
        active={p.name for p in guards.glob(PREFIX+"_*") if (p/"invocation.json").exists() and not (p/"outcome.json").exists()}
        active.update(PREFIX+"_"+s for s in children)
        if tasks and len(active)<8:
            old,cmd=tasks.pop(0);name="admitted_"+old
            if (guards/(PREFIX+"_"+old)/"invocation.json").exists():continue
            handle=(SCRATCH/(PREFIX+"_"+name+"_launcher.log")).open("xb")
            p=subprocess.Popen([sys.executable,"-B","software/stage1_solver/tools/"+PREFIX+"_launch.py",name,*cmd],cwd=ROOT,stdout=handle,stderr=subprocess.STDOUT)
            event(name=name,previous=old,prior_worker_started=False);children[name]=(p,handle)
        else:
            time.sleep(2)
