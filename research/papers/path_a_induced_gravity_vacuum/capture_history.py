"""Read the closed systemd guard's evidence; peak and exit status require its final sample."""
import json
import platform
import subprocess
import sys
from importlib.metadata import version
from pathlib import Path
from common import ROOT, guard, read, sha, write, require

def receipt(folder):
    inv=read(folder/"invocation.json");dur=read(folder/"duration-validation.json")
    lim=read(folder/"limit-validation.json");end=read(folder/"outcome.json")
    raw=[json.loads(l) for l in (folder/"resource-samples.jsonl").read_text().splitlines()]
    require(inv["pool"]=="paper6-path-a" and lim["verified"] and end["limitsVerified"] and dur["verified"]
            and lim["actual"]["memory.swap.max"]=="0" and dur["actual"]["RuntimeMaxUSec"]=="infinity"
            and int(lim["actual"]["pids.max"])==64 and inv["seconds"]==0
            and inv["wallDeadlineSeconds"] is None and inv["inactivityDeadlineSeconds"] is None,"guard "+folder.name)
    swap=max(int(r["memory.swap.current"]) for r in raw)
    require(swap==0 and len(raw)>0,"observed swap or missing samples")
    files={p.name:sha(p) for p in sorted(folder.iterdir()) if p.is_file()}
    return dict(id=folder.name,pool=inv["pool"],unit=inv["unit"],command=inv["command"],started=inv["startedUtc"],outcome=end,
                limits=lim["actual"],limitsVerified=end["limitsVerified"],duration=dur,RuntimeMaxUSec=dur["actual"]["RuntimeMaxUSec"],
                wallDeadlineSeconds=inv["wallDeadlineSeconds"],inactivityDeadlineSeconds=inv["inactivityDeadlineSeconds"],
                cpuDeadlineSeconds=None if inv["seconds"]==0 else inv["seconds"],resource_window=[raw[0]["utc"],raw[-1]["utc"]],
                peak_bytes=max(int(r["memory.peak"]) for r in raw),sampled_bytes=max(int(r["memory.current"]) for r in raw),
                swap_bytes=swap,receipt_sha256=files)

def main():
    guard()
    dirs=list((ROOT.parents[2]/"_scratch/s11c").glob("paper6_path_a_*"))
    dirs+=list((ROOT/"_scratch/s11c").glob("paper6_r1_*"))
    dirs+=list((ROOT/"_scratch/s11c").glob("paper6_r2_*"))
    entries=[receipt(p) for p in sorted(dirs) if (p/"outcome.json").exists()]
    write(ROOT/"validation/PREPARATION_HISTORY.json",dict(scope="Completed jobs before assembling the immutable scientific payload.",runs=entries))
    write(ROOT/"validation/ENVIRONMENT.json",dict(python=sys.version,system=platform.platform(),libraries={p:version(p) for p in ["sympy","matplotlib","Pillow"]},
       binaries={p:subprocess.run(cmd,capture_output=True,text=True).stdout.splitlines()[:1] for p,cmd in
       [("TeX",["pdflatex","--version"]),("BibTeX",["bibtex","--version"])]},
       wolframscript_sha256=sha(__import__("shutil").which("wolframscript")),rendering="Poppler pdftoppm, 110 dpi; fixed SOURCE_DATE_EPOCH=1796428800",guarded_tasks=64))

if __name__=="__main__":
    main()
