"""Bind closed receipts to the already-tested ZIP and verify the distribution member by member."""
import argparse
import hashlib
import json
import os
import shutil
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo
from common import ROOT, guard, item, read, require, sha, write
from capture_history import receipt
from validate_package import check_hashes

def copy_closed(kind,folder):
    meta=receipt(folder)
    require(meta["outcome"]["exitCode"]==0,kind+" exit")
    dest=ROOT/"validation/receipts"/kind
    dest.mkdir(parents=True,exist_ok=True)
    for name,digest in meta["receipt_sha256"].items():
        target=dest/name
        if folder.resolve()!=dest.resolve():
            shutil.copyfile(folder/name,target)
        require(sha(target)==digest,kind+" "+name)
    return meta

def main():
    guard()
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--from-recorded",action="store_true",help="repack the distribution with its shipped closed receipts")
    recorded=parser.parse_args().from_recorded
    logs=ROOT/"_scratch/s11c"
    reference=read(ROOT/"release/RELEASE.json")
    zipfile=ROOT/"release"/reference["archive"]
    assembly=logs/"paper6_r2_publication_assembly"
    if recorded or not assembly.exists():
        assembly=ROOT/"validation/receipts/assembly"
    # Retain the original name even when the bytes were shipped with a distribution.
    ass=copy_closed("assembly",assembly)
    ass["id"]=Path(read(assembly/"invocation.json")["logDirectory"]).name
    stand=ROOT/"validation/receipts/standalone" if recorded else logs/"paper6_r2_clean_rebuild"
    verify=copy_closed("standalone",stand)
    verify["id"]=Path(read(stand/"invocation.json")["logDirectory"]).name
    result=read(stand/"rebuild-result.json")
    require(result["guard_unit"]==verify["unit"] and result["archive_sha256"]==sha(zipfile)==reference["sha256"]
        and result["passed"] and result["fresh_directory"] and not result["build_uses_git"],"standalone archive binding")
    require(ass["command"][-1]=="assemble.py" and verify["command"][-1]=="standalone_check.py","guard roles")
    for role,rec in (("assembly",ass),("standalone",verify)):
        result[role+"_guard"]=rec
    write(ROOT/"release/STANDALONE_RESULT.json",result)
    history=read(ROOT/"validation/PREPARATION_HISTORY.json")
    history.update(scope="Production history through release assembly and clean-directory verification; the transport envelope binds the closed receipts to the immutable payload.",
                   release_assembly=ass["unit"],standalone=verify["unit"])
    history["runs"] += [ass,verify]
    messages=read(ROOT/"validation/rejected_wolfram/wolfram.json")["kernel_messages"]
    lines=sum("::" in line for f in ("wolfram.stdout","wolfram.stderr") for line in (ROOT/"validation/rejected_wolfram"/f).read_text().splitlines())
    history["wolfram_history"]=dict(rejected_job="paper6_r1_paired",rejected_kernel_messages=messages,
        rejected_diagnostic_lines=lines,accepted_streams="calculations/",accepted_kernel_messages=sum(r["kernel_messages"] for r in result["fresh_serial_wolfram"].values()),
        strict_zero_message_history=(messages==0 and lines==0))
    write(ROOT/"validation/RUN_HISTORY.json",history)
    check_hashes()
    require(result["total"]==len(result["checks"]) and all(v["passed"] for v in result["checks"]),"clean checks")
    # The sealed payload has deliberately no dependency on the outcome of testing it.
    # A second ZIP ships the untouched payload and its post-execution evidence together.
    with ZipFile(zipfile) as core:
        index=read(ROOT/"OUTPUT_HASHES.json")
        raw={p:core.read(p) for p in core.namelist()}
        require(all(sha(ROOT/r["path"])==hashlib.sha256(raw[r["path"]]).hexdigest() for r in index["files"]),"payload or local file changed")
    extra=[zipfile,ROOT/"release/RELEASE.json",ROOT/"release/STANDALONE_RESULT.json",ROOT/"validation/RUN_HISTORY.json"]
    extra.extend(p for p in sorted((ROOT/"validation/receipts").rglob("*")) if p.is_file())
    for path in extra:
        key=path.relative_to(ROOT).as_posix()
        require(key not in raw,key)
        raw[key]=path.read_bytes()
    members={name:hashlib.sha256(data).hexdigest() for name,data in sorted(raw.items())}
    raw["DISTRIBUTION_INDEX.json"]=(json.dumps(members,indent=2)+"\n").encode()
    out=ROOT/"release"/reference["distribution"]
    with ZipFile(out,"w") as z:
        for name,data in sorted(raw.items()):
            info=ZipInfo(name,(2026,12,5,0,0,0));info.external_attr=0o100644<<16
            z.writestr(info,data,compress_type=ZIP_DEFLATED,compresslevel=9)
    with ZipFile(out) as z:
        require(z.testzip() is None and sorted(z.namelist())==sorted(raw) and
                all(z.read(p)==data for p,data in raw.items()),"transport byte comparison")
    write(ROOT/"release/DISTRIBUTION.json",dict(distribution=item(out),member_count=len(raw),
          member_index_sha256=hashlib.sha256(raw["DISTRIBUTION_INDEX.json"]).hexdigest(),
          payload=item(zipfile),history=item(ROOT/"validation/RUN_HISTORY.json"),
          standalone=item(ROOT/"release/STANDALONE_RESULT.json"),all_members_verified=True))
    print("Verified distribution members",len(raw),"closed guards",len(history["runs"]))
if __name__=="__main__":
    main()
