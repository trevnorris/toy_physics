"""Wait for the serial Wolfram lane, then verify a certified finite-bilayer root."""
import time
from path_a_stage3_a3a_common import ROOT,DATA,PREFIX
from path_a_stage3_a3a_launch import launch
guards=ROOT/"_scratch/s11c"
while not (guards/(PREFIX+"_poles_wolfram")/"outcome.json").exists() or sum((p/"invocation.json").exists() and not (p/"outcome.json").exists() for p in guards.glob(PREFIX+"_*"))>=7:
    time.sleep(4)
launch("fem_wolfram",["wolframscript","-file","software/stage1_solver/tools/"+PREFIX+"_fem.wl",str((DATA/(PREFIX+"_fem_wolfram.jsonl")).relative_to(ROOT))])
