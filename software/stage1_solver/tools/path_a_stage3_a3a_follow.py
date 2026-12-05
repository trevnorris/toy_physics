"""Wait locally for a worker before launching the outstanding independent checks."""
import subprocess
import sys
import time
from path_a_stage3_a3a_common import ROOT,SCRATCH,PREFIX,DATA
from path_a_stage3_a3a_launch import launch
guards=ROOT/"_scratch/s11c"
tool="software/stage1_solver/tools/"+PREFIX
def ready():
    return len([d for d in guards.glob(PREFIX+"_*") if (d/"invocation.json").exists() and not (d/"outcome.json").exists()])<7
jobs=[("gap_critical",[sys.executable,"-B",tool+"_gap_critical.py"]),("wolfram_analytic",["wolframscript","-file",tool+"_validation.wl",str((DATA/(PREFIX+"_validation_wolfram.jsonl")).relative_to(ROOT))])]
for name,cmd in jobs:
    while not ready():
        time.sleep(3)
    launch(name,cmd)
