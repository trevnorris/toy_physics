"""Checkout-only distribution-name and receipt audit. The offline scientific rebuild uses no Git."""
import base64
import hashlib
import json
from pathlib import Path
import subprocess
from zipfile import ZipFile
from common import ROOT,guard,read,sha,write,require
from validate_package import hashes

def main():
    guard()
    index=read(ROOT/"OUTPUT_HASHES.json")["sha256"]
    ignored=subprocess.run(["git","check-ignore","--no-index","-z","--stdin"],cwd=ROOT,
        input=("\0".join(index)+"\0").encode(),capture_output=True)
    require(ignored.returncode==1 and not ignored.stdout and hashes()==len(index),"checkout hash visibility")
    zen=read(ROOT/"release/ZENODO_REBUILD.json");science=read(ROOT/"release/STANDALONE_RESULT.json")
    history=read(ROOT/"validation/RUN_HISTORY.json")["runs"]
    receipts=history+zen["additional_closed_receipts"]
    require(len({r["unit"] for r in receipts})==len(receipts),"duplicate receipt")
    for r in receipts:
        for name,entry in r["files"].items():
            require(hashlib.sha256(base64.b64decode(entry["base64"],validate=True)).hexdigest()==entry["sha256"],(r["role"],name))
        require(r["limitsVerified"] and r["swap_bytes"]==0 and all(r[key] is None for key in ("cpu_deadline","wall_deadline","inactivity_deadline")),r["role"])
    require([(r["role"],r["kernel_marker_lines"]) for r in receipts if r["kernel_marker_lines"]]==[],"diagnostic provenance")
    for r in (zen,science):
        archive=ROOT/"release"/r["archive"]
        require(sha(archive)==r["sha256"] and r["passed"] and r["git_invocations"]==0 and r["kernel_messages"]==r["marker_lines"]==0,r["archive"])
        require(subprocess.run(["git","check-ignore","-q","--",str(archive)],cwd=ROOT).returncode==0,"local ZIP policy")
    zfile=ROOT/"release/paper6b-zenodo.zip"
    require((ROOT/"release/paper6b-zenodo.zip.sha256").read_text().split()==[sha(zfile),zfile.name],"detached digest")
    with ZipFile(zfile) as z:
        require(all(not p.endswith(".raw.jsonl") for p in z.namelist()),"bulk chunk")
    write(ROOT/"release/FINAL_VERIFICATION.json",dict(indexed=len(index),ignored_indexed=0,archive_sha256=sha(zfile),manuscript_sha256=sha(ROOT/"manuscript.pdf"),
           closed_guard_records_checked=len(receipts),raw_receipt_files_checked=sum(len(r["files"]) for r in receipts),
           workload_marker_lines=sum(r["workload_marker_lines"] for r in receipts),historical_kernel_diagnostic_lines=0,accepted_kernel_messages=0,upstream_producer_runs=0,baseline=read(ROOT/"SOURCE_MANIFEST.json")["baseline"]))
if __name__=="__main__":main()
