"""Run the uniform two-window sign test and keep Wolfram kernels serial."""
import time
import sys
from path_a_stage3_a3a_common import ROOT,DATA,PREFIX
from path_a_stage3_a3a_launch import launch
guards=ROOT/"_scratch/s11c";tool="software/stage1_solver/tools/"+PREFIX+"_window"
launch("window_sympy",[sys.executable,"-B",tool+".py"])
while not (guards/(PREFIX+"_fem_wolfram")/"outcome.json").exists():time.sleep(3)
launch("window_wolfram",["wolframscript","-file",tool+".wl",str((DATA/(PREFIX+"_window_wolfram.jsonl")).relative_to(ROOT))])
