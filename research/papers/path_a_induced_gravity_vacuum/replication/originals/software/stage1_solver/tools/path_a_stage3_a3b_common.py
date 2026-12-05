"""Fixed benchmark, immutable inputs, guard receipts and incremental output."""
from pathlib import Path
import hashlib
import json
import os
import subprocess
import sys

ROOT=Path(__file__).resolve().parents[3]
P="path_a_stage3_a3b"
HEAD="6fd552fb86eb95f0fe6a75208c0d1529919185f3"
A2="5e27d1d203c6c852937c25a1ee7c367474e8a203"
M=ROOT/"research/pde_ledger_v3/_measurements"
D=M/(P+"_data")
G=ROOT/"_scratch/s11c"
S=ROOT/"_scratch"/P
TOOLS=Path(__file__).resolve().parent
REPORTS=TOOLS.parent/"reports"
SOURCE=M/"path_a_stage2_a2_data/sources.jsonl"
DEFECT=M/"path_b_stage1_b1_data/neutral_up.json.gz"
PINS={SOURCE:"3013e05bdb2be59a189dabbee87972dd42d95cb4676c153b3cfd7189059d05dc",
      DEFECT:"3ae4007f61a9b25e2c18a1016233391a8090ab5f47462cb0f67544586a41ee86"}
def sha(p):
    with p.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()
def rel(p):return str(p.relative_to(ROOT))
def verify():
    if subprocess.check_output(["git","rev-parse","HEAD"],cwd=ROOT,text=True).strip()!=HEAD or any(sha(p)!=v for p,v in PINS.items()):
        raise RuntimeError("Immutable baseline mismatch")
def output(tag):return D/(P+"_"+tag+".jsonl")
def read(tag):
    with output(tag).open() as f:return [json.loads(line) for line in f]
class Ledger:
    def __init__(self,tag):
        inv=json.loads(Path(os.environ["S11C_POOLED_GUARD_MANIFEST"]).read_text())
        if inv["pool"]!="path-a-stage3-a3b":raise ValueError("Incorrect pool")
        self.stream=output(tag).open("x")
    def emit(self,kind,**values):
        print(json.dumps(dict(object=kind,**values),default=str,allow_nan=False),file=self.stream,flush=True)
def launch(tag,command):
    verify()
    folder=G/(P+"_"+tag)
    if folder.exists():raise FileExistsError(folder)
    with (S/(P+"_"+tag+"_pin.json")).open("x") as f:
        json.dump(dict(head=HEAD,stageA2=A2,inputs={rel(p):v for p,v in PINS.items()},command=command,
                       sources={rel(p):sha(p) for p in sorted(TOOLS.glob(P+"_*")) if p.is_file()}),f)
    args=[sys.executable,"scripts/s11c_guarded_run.py","--pool","path-a-stage3-a3b","--memory-gib","3","--log-directory",rel(folder)]
    if command[0]=="wolframscript":args+=["--tasks-max","64"]
    subprocess.run(args+["--"]+command,cwd=ROOT,check=True)
if __name__=="__main__":launch(sys.argv[1],sys.argv[2:])
