"""Save terminal raw hashes and dispatch the six non-overlapping continuations."""
import json
import subprocess
import sys
import time
from path_a_stage3_a3a_common import ROOT,DATA,PREFIX,SCRATCH,sha
guards=ROOT/"_scratch/s11c"
stops=[json.loads(l)["run"] for l in (SCRATCH/(PREFIX+"_authorized_stop.jsonl")).open()]
while not all((guards/p/"outcome.json").exists() for p in stops):time.sleep(1)
jobs=[];refs=[]
for p in stops:
    inv=json.loads((guards/p/"invocation.json").read_text())
    group,n,part=inv["command"][-3:];name="census_"+group+n+"_"+part
    path=DATA/(PREFIX+"_"+name+".jsonl")
    refs.append(dict(run=p,original=str(path.relative_to(ROOT)),sha256=sha(path),bytes=path.stat().st_size,rows=sum(1 for l in path.open())))
    jobs.append(("remaining_"+group+n+"_"+part,group,part))
(SCRATCH/(PREFIX+"_stopped_payloads.json")).write_text(json.dumps(refs,indent=2)+"\n")
running={}
with (SCRATCH/(PREFIX+"_resume_jobs.jsonl")).open("x") as out:
    while jobs or running:
        for name,(proc,handle) in list(running.items()):
            if proc.poll() is not None:
                handle.close();print(json.dumps(dict(run=name,exit=proc.returncode)),file=out,flush=True);del running[name]
        active={d.name for d in guards.glob(PREFIX+"_*") if (d/"invocation.json").exists() and not(d/"outcome.json").exists()}
        active.update(PREFIX+"_"+name for name in running)
        if jobs and len(active)<6:
            name,g,part=jobs.pop(0)
            handle=(SCRATCH/(PREFIX+"_"+name+"_launcher.log")).open("xb")
            proc=subprocess.Popen([sys.executable,"-B","software/stage1_solver/tools/"+PREFIX+"_launch.py",name,sys.executable,"-B","software/stage1_solver/tools/"+PREFIX+"_resume.py",g,part],cwd=ROOT,stdout=handle,stderr=subprocess.STDOUT)
            running[name]=(proc,handle)
        else:time.sleep(3)
