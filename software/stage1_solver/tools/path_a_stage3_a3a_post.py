"""Wake on input and guard completion, then reduce and render the evidence once."""
import json
import sys
import time
from path_a_stage3_a3a_common import ROOT,DATA,PREFIX
from path_a_stage3_a3a_launch import launch
guards=ROOT/"_scratch/s11c";tool="software/stage1_solver/tools/"+PREFIX
def ready():
    return sum((p/"invocation.json").exists() and not (p/"outcome.json").exists() for p in guards.glob(PREFIX+"_*"))<7
def wait_for(test):
    while not test():time.sleep(5)
def finished(tag):
    for p in guards.glob(PREFIX+"_*"):
        if p.name.endswith("_"+tag) and (p/"outcome.json").exists():
            return json.loads((p/"outcome.json").read_text())["exitCode"]==0
    return False
def python(tag):launch(tag,[sys.executable,"-B",tool+"_"+tag+".py"])
wait_for(lambda:finished("asymptotics_wolfram") and ready())
launch("poles_wolfram",["wolframscript","-file",tool+"_poles.wl",str((DATA/(PREFIX+"_poles_wolfram.jsonl")).relative_to(ROOT))])
wait_for(lambda:all(finished("response_"+p+str(n)) for p in ("PathB","Mix1","Mix2") for n in (2,3)) and finished("asymptotics") and ready())
python("compare")
wait_for(lambda:all(finished(tag) for tag in ["onsets_heavy","onsets_bilayer","conformal_gap",*["transition_"+p+str(n) for p in ("PathB","Mix1","Mix2") for n in (2,3)]]) and all(finished("grid_composite_"+str(n)+"_"+p) for n in (2,3) for p in ("PathB","Mix1","Mix2")) and ready())
python("measure");python("figure");python("report")
