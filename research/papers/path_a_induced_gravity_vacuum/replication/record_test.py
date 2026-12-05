"""Bind the completed clean extraction's receipt and outcomes to the exact upload file."""
import argparse
import hashlib
from pathlib import Path
from zipfile import ZipFile
from support import guard,digest,read,require,write

def main():
    guard()
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive",type=Path);parser.add_argument("receipt",type=Path);parser.add_argument("result",type=Path)
    a=parser.parse_args();receipt=a.receipt
    test=read(receipt/"reader-rebuild.json");outcome=read(receipt/"outcome.json")
    inv=read(receipt/"invocation.json");limits=read(receipt/"limit-validation.json");duration=read(receipt/"duration-validation.json")
    import json
    samples=[json.loads(l) for l in (receipt/"resource-samples.jsonl").read_text().splitlines()]
    require(inv["unit"]==test["guard_unit"]==outcome["unit"] and outcome["exitCode"]==0 and outcome["limitsVerified"]
            and limits["verified"] and duration["verified"] and inv["pool"]=="paper6-path-a" and inv["tasksMax"]==64
            and inv["seconds"]==0 and inv["wallDeadlineSeconds"] is None and inv["inactivityDeadlineSeconds"] is None
            and limits["actual"]["memory.swap.max"]=="0" and duration["actual"]["RuntimeMaxUSec"]=="infinity","guard receipt")
    require(max(int(s["memory.swap.current"]) for s in samples)==0,"observed swap")
    with ZipFile(a.archive) as z:
        require(z.testzip() is None and hashlib.sha256(z.read("SHA256SUMS")).hexdigest()==test["deposit_checksums_sha256"],"deposit checksum list")
        require(len(z.infolist())==1+test["checked_members"],"deposit member count")
    write(a.result,dict(archive=a.archive.name,sha256=digest(a.archive),bytes=a.archive.stat().st_size,passed=True,
                        outcome=outcome,swap_bytes=0,peak_bytes=max(int(s["memory.peak"]) for s in samples),
                        pool=inv["pool"],limits=limits,duration=duration,receipt_sha256={p.name:digest(p) for p in sorted(receipt.iterdir()) if p.is_file()},
                        **test))
if __name__=="__main__":main()
