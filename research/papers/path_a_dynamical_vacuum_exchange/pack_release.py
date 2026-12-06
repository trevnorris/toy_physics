"""Construct deterministic scientific and deposit archives from file bytes."""
import argparse
import hashlib
from pathlib import Path
from zipfile import ZIP_DEFLATED,ZipFile,ZipInfo
from common import ROOT,BASE,guard,read,write,sha,require
from inventory import members,products
def make_zip(path,records):
    with ZipFile(path,"w") as archive:
        for name,data in sorted(records.items()):
            info=ZipInfo(name,(2026,12,5,0,0,0))
            info.external_attr=0o100644<<16
            archive.writestr(info,data,compress_type=ZIP_DEFLATED,compresslevel=9)
    with ZipFile(path) as archive:
        require(archive.testzip() is None and len(archive.namelist())==len(records),"ZIP integrity")
def main():
    guard()
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode",choices=["core","zenodo"]);mode=parser.parse_args().mode
    release=ROOT/"release";release.mkdir(exist_ok=True)
    paths=members()
    if mode=="core":
        write(ROOT/"OUTPUT_HASHES.json",dict(baseline=BASE,sha256={n:sha(ROOT/n) for n in paths},rebuilt=products()))
        paths+=["OUTPUT_HASHES.json"]
        target=release/"paper6b-science.zip"
        make_zip(target,{n:(ROOT/n).read_bytes() for n in paths})
        write(release/"RELEASE.json",dict(archive=target.name,sha256=sha(target),members=len(paths),indexed=len(paths)-1,
            manuscript_sha256=sha(ROOT/"manuscript.pdf"),output_hashes_sha256=sha(ROOT/"OUTPUT_HASHES.json")))
    else:
        record=read(release/"STANDALONE_RESULT.json")
        require(record["passed"] and record["scientific_sha256"]==read(release/"RELEASE.json")["sha256"],"untested scientific ZIP")
        paths+=["OUTPUT_HASHES.json","release/RELEASE.json","release/STANDALONE_RESULT.json","validation/RUN_HISTORY.json"]
        data={n:(ROOT/n).read_bytes() for n in paths}
        data["SHA256SUMS"]="".join(hashlib.sha256(v).hexdigest()+"  "+k+"\n" for k,v in sorted(data.items())).encode()
        target=release/"paper6b-zenodo.zip";make_zip(target,data)
        target.with_suffix(".zip.sha256").write_text(sha(target)+"  "+target.name+"\n")
        write(release/"ZENODO_RELEASE.json",dict(archive=target.name,sha256=sha(target),members=len(data),bytes=target.stat().st_size))
if __name__=="__main__":main()
