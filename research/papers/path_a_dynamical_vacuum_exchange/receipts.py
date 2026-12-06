"""Embed the complete closed guard records and bind the archive to its extraction test."""
import argparse
import base64
import json
from common import ROOT,guard,read,write,sha,require
from pathlib import Path
def receipt(folder):
    inv=read(folder/"invocation.json");lim=read(folder/"limit-validation.json");end=read(folder/"outcome.json");dur=read(folder/"duration-validation.json")
    values=[json.loads(l) for l in (folder/"resource-samples.jsonl").read_bytes().splitlines()]
    require(inv["pool"]=="paper6b-vacuum" and inv["tasksMax"]==64 and inv["seconds"]==0 and inv["wallDeadlineSeconds"] is None and inv["inactivityDeadlineSeconds"] is None and lim["actual"]["memory.swap.max"]=="0" and lim["verified"] and dur["actual"]["RuntimeMaxUSec"]=="infinity" and end["limitsVerified"],"containment "+folder.name)
    swap=max(int(v["memory.swap.current"]) for v in values);require(swap==0,"swap")
    files={p.name:{"sha256":sha(p),"base64":base64.b64encode(p.read_bytes()).decode()} for p in sorted(folder.iterdir()) if p.is_file()}
    marker=sum(b"::" in line for n in ["kernel.stdout","kernel.stderr"] if (folder/n).exists() for line in (folder/n).read_bytes().splitlines())
    return dict(role=folder.name,unit=inv["unit"],exit_code=end["exitCode"],limits=lim["actual"],duration=dur,limitsVerified=end["limitsVerified"],swap_bytes=swap,
                workload_marker_lines=sum(b"::" in line for n in ("stdout","stderr") if (folder/n).is_file() for line in (folder/n).read_bytes().splitlines()),
                wall_deadline=None,cpu_deadline=None,inactivity_deadline=None,kernel_marker_lines=marker,peak_bytes=max(int(v["memory.peak"]) for v in values),
                sampled_peak_bytes=max(int(v["memory.current"]) for v in values),files=files)
def main():
    guard();parser=argparse.ArgumentParser();parser.add_argument("stage",choices=["core","zenodo"])
    parser.add_argument("--extraction",help="closed guard directory for the archive under test")
    parser.add_argument("--assembly",default="assembly_release")
    args=parser.parse_args();stage=args.stage
    dirs=ROOT/"_scratch/s11c"
    logs=[receipt(p.parent) for p in sorted(dirs.glob("*/outcome.json"))]
    name=args.extraction or ("standalone_release" if stage=="core" else "zenodo_extract")
    result=read(dirs/name/"standalone.json")
    rec=next(r for r in logs if r["role"]==name)
    require(rec["exit_code"]==0 and result["passed"] and sha(ROOT/"release"/result["archive"])==result["sha256"],name)
    if stage=="core":
        assembly=next(r for r in logs if r["role"]==args.assembly)
        require(assembly["exit_code"]==0,"scientific assembly")
        write(ROOT/"validation/RUN_HISTORY.json",dict(baseline_stage="through scientific archive extraction",runs=logs,
              strict_zero_kernel_message_history=all(r["kernel_marker_lines"]==0 for r in logs),
              strict_zero_workload_marker_history=all(r["workload_marker_lines"]==0 for r in logs),
              accepted_kernel_messages=result["kernel_messages"],upstream_producer_runs=0))
        write(ROOT/"release/STANDALONE_RESULT.json",dict(**result,assembly_guard=assembly,standalone_guard=rec))
    else:
        write(ROOT/"release/ZENODO_REBUILD.json",dict(**result,guard=rec,closed_runs=len(logs),additional_closed_receipts=[r for r in logs if r["role"] not in {v["role"] for v in read(ROOT/"validation/RUN_HISTORY.json")["runs"]}]))
if __name__=="__main__":main()
