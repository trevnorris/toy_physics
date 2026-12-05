"""Complete independent jobs as their input data and free worker slots become available."""
import json
import sys
import time
from path_a_stage3_a3a_common import ROOT,DATA,PREFIX,SCRATCH
from path_a_stage3_a3a_launch import launch
guards=ROOT/"_scratch/s11c";to="software/stage1_solver/tools/"+PREFIX
def idle():
    return sum((p/"invocation.json").exists() and not (p/"outcome.json").exists() for p in guards.glob(PREFIX+"_*"))<7
def complete(name,n):
    files=DATA.glob(PREFIX+"_census_"+name+"*.jsonl")
    return sum(l.startswith('{"object": "winding"') for p in files for l in p.open())==2*n
items=[("conformal_gap","conformal",None),("asymptotics","asymptotics",None),("asymptotics_wolfram","asymptotics.wl","wolfram"),("onsets_bilayer","onsets","bilayer"),("onsets_heavy","onsets","heavy")]
with (SCRATCH/(PREFIX+"_finish_events.jsonl")).open("x") as log:
    while items:
        chosen=None
        if idle():
            for item in items:
                name,script,arg=item
                if arg=="wolfram" and not (guards/(PREFIX+"_wolfram_analytic")/"outcome.json").exists():continue
                if arg in ("bilayer","heavy") and not complete(arg,48 if arg=="bilayer" else 64):continue
                chosen=item;break
        if chosen is None:
            time.sleep(5);continue
        name,script,arg=chosen
        cmd=(["wolframscript","-file",to+"_"+script,str((DATA/(PREFIX+"_"+name+".jsonl")).relative_to(ROOT))] if arg=="wolfram" else
             [sys.executable,"-B",to+"_"+script+".py"]+([arg] if arg else []))
        try:
            launch(name,cmd)
            print(json.dumps({"name":name,"exit":0}),file=log,flush=True)
        except Exception as e:
            print(json.dumps({"name":name,"error":str(e)}),file=log,flush=True)
        items.remove(chosen)
