"""Fixed-date ZIP with separate digests for the payload and archive."""
import json
from zipfile import ZIP_DEFLATED,ZipFile,ZipInfo
from common import ROOT, BASE, guard, item, read, require, sha, write
from inventory import product_names,payload_names
from validate_package import check_hashes
def main():
    guard()
    require(read(ROOT/"validation/VALIDATION.json")["failures"]==[],"validation")
    files=[item(ROOT/p) for p in payload_names()]
    write(ROOT/"OUTPUT_HASHES.json",{"baseline":BASE,"algorithm":"SHA-256","files":files})
    check_hashes()
    out=ROOT/"release";out.mkdir(exist_ok=True)
    target=out/("paper6-"+BASE[:8]+".zip")
    manifest=dict(baseline=BASE,files=files+[item(ROOT/"OUTPUT_HASHES.json")],rebuild_products=product_names())
    with ZipFile(target,"w",compression=ZIP_DEFLATED,compresslevel=9) as z:
        def put(name,data):
            info=ZipInfo(name,(2026,12,5,0,0,0))
            info.external_attr=0o100644<<16
            z.writestr(info,data,compress_type=ZIP_DEFLATED,compresslevel=9)
        for r in manifest["files"]:
            put(r["path"],(ROOT/r["path"]).read_bytes())
        put("PAYLOAD_MANIFEST.json",(json.dumps(manifest,indent=2)+"\n").encode())
    write(out/"RELEASE.json",dict(archive=target.name,sha256=sha(target),bytes=target.stat().st_size,baseline=BASE,
       output_hashes_sha256=sha(ROOT/"OUTPUT_HASHES.json"),manuscript_sha256=sha(ROOT/"manuscript.pdf"),
       payload_files=len(files)+2,standalone_result="STANDALONE_RESULT.json",distribution="paper6-round2.zip",distribution_index="DISTRIBUTION.json"))
if __name__=="__main__":
    main()

