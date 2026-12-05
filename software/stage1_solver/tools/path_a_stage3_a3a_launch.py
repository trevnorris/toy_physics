"""Pin the inputs to each distinct pooled job before launch."""
import json
import subprocess
import sys
from pathlib import Path
from path_a_stage3_a3a_common import ROOT, PREFIX, DATA, SCRATCH, LOCK, SPECTRUM, SPECTRUM_SHA, sha
def launch(name,command):
    scripts=Path(__file__).parent
    if subprocess.check_output(["git","rev-parse","HEAD"],text=True,cwd=ROOT).strip()!=LOCK or sha(SPECTRUM)!=SPECTRUM_SHA:
        raise ValueError("Baseline mismatch")
    folder=ROOT/"_scratch/s11c"/(PREFIX+"_"+name)
    if folder.exists():
        raise FileExistsError(folder)
    with (SCRATCH/(PREFIX+"_"+name+"_pin.json")).open("x") as out:
        json.dump({"lock":LOCK,"spectrum":SPECTRUM_SHA,"command":command,"sources":{str(p.relative_to(ROOT)):sha(p) for p in sorted(scripts.glob(PREFIX+"_*")) if p.is_file()}},out)
    args=[sys.executable,"scripts/s11c_guarded_run.py","--pool","path-a-stage3-a3a","--memory-gib","3","--log-directory",str(folder.relative_to(ROOT))]
    if command[0]=="wolframscript":
        args+=["--tasks-max","64"]
    subprocess.run(args+["--"]+command,check=True,cwd=ROOT)
if __name__=="__main__":
    launch(sys.argv[1],sys.argv[2:])
