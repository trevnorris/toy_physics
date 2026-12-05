"""Extract only verified regular files; delete and regenerate every publication product."""
import shutil
import re
import json
import os
from pathlib import Path,PurePosixPath
import subprocess
import sys
import tempfile
from zipfile import ZipFile
from common import BASE, ROOT, guard, read, require, sha, write
def main():
    guard()
    release=read(ROOT/"release/RELEASE.json")
    archive=ROOT/"release"/release["archive"]
    checks=[]
    def check(label,ok):
        checks.append({"check":label,"passed":bool(ok)})
        require(ok,label)
    check("detached archive checksum",sha(archive)==release["sha256"])
    with tempfile.TemporaryDirectory(prefix="paper6-offline-") as tmp:
        clean=Path(tmp)/"paper";clean.mkdir()
        fresh=not any(clean.iterdir()) and not (clean/".git").exists()
        check("new extraction starts empty without Git metadata",fresh)
        with ZipFile(archive) as z:
            names=z.namelist()
            (clean/"PAYLOAD_MANIFEST.json").write_bytes(z.read("PAYLOAD_MANIFEST.json"))
            index=read(clean/"PAYLOAD_MANIFEST.json")
            check("baseline",index["baseline"]==BASE)
            mapped={r["path"]:r for r in index["files"]}
            check("ZIP membership",len(set(names))==len(names)==len(mapped)+1 and set(names)==set(mapped)|{"PAYLOAD_MANIFEST.json"})
            for name,r in mapped.items():
                parts=PurePosixPath(name).parts
                check("safe "+name,parts and not PurePosixPath(name).is_absolute() and ".." not in parts and "\\" not in name and z.getinfo(name).external_attr>>16==0o100644)
                dest=clean/name
                dest.parent.mkdir(parents=True,exist_ok=True)
                dest.write_bytes(z.read(name))
                check("extract "+name,sha(dest)==r["sha256"] and dest.stat().st_size==r["bytes"])
        check("output index bound",sha(clean/"OUTPUT_HASHES.json")==release["output_hashes_sha256"])
        products=index["rebuild_products"]
        check("complete excision",set(products)<=set(mapped) and {"manuscript.pdf","calculations/paired.json","calculations/bounds_wolfram.json","VISUAL_REVIEW.json","validation/VALIDATION.json"}<=set(products))
        for name in products:
            (clean/name).unlink()
        check("empty generated products",not any((clean/p).exists() for p in products))
        env=os.environ.copy();env.pop("PYTHONPATH",None)
        env.update(PYTHONDONTWRITEBYTECODE="1",MPLCONFIGDIR=str(Path(tmp)/"mpl"),TZ="UTC",LC_ALL="C",SOURCE_DATE_EPOCH="1796428800")
        probe=Path(tmp)/"no-git";probe.mkdir()
        calls=Path(tmp)/"git-attempts"
        shim=probe/"git"
        shim.write_text("#!/bin/sh\nprintf '%s\\n' attempted >> \"$PAPER6_GIT_ATTEMPTS\"\nexit 126\n")
        shim.chmod(0o755)
        for key in list(env):
            if key.startswith("GIT_"):
                del env[key]
        env.update(PATH=str(probe)+os.pathsep+env["PATH"],PAPER6_GIT_ATTEMPTS=str(calls),GIT_CEILING_DIRECTORIES=str(clean.parent))
        check("Git command intercepted",shutil.which("git",path=env["PATH"])==str(shim))
        proc=subprocess.run([sys.executable,"-B","reproduce.py"],cwd=clean,env=env,
                            stdout=subprocess.PIPE,stderr=subprocess.PIPE)
        if proc.returncode:
            sys.stderr.buffer.write(proc.stdout+proc.stderr)
        git_calls=calls.read_text().splitlines() if calls.exists() else []
        check("no Git metadata or attempted Git commands",not git_calls and not list(clean.rglob(".git")))
        check("clean rebuild exit",proc.returncode==0)
        check("clean rebuild diagnostic markers",b"::" not in proc.stdout+proc.stderr)
        for r in index["files"]:
            check(("rebuilt " if r["path"] in products else "preserved ")+r["path"],sha(clean/r["path"])==r["sha256"])
        for name in ("build/manuscript.log","build/manuscript.blg"):
            (clean/name).unlink()
        check("checkout hash verification without ignored typesetting logs",not any((clean/"build").glob("*.log")) and not any((clean/"build").glob("*.blg")))
        subprocess.run([sys.executable,"-B","validate_package.py","--hashes"],cwd=clean,env=env,check=True)
        diagnostics={}
        for name,prefix in [("wolfram","wolfram"),("bounds_wolfram","bounds"),("boundary_wolfram","boundary")]:
            p=clean/"calculations"
            diagnostics[prefix]=dict(kernel_messages=read(p/(name+".json"))["kernel_messages"],
               marker_lines=sum("::" in line for f in [p/(prefix+".stdout"),p/(prefix+".stderr"),p/(name+".json")] for line in f.read_text().splitlines()))
        out=dict(baseline=BASE,archive_sha256=sha(archive),manuscript_sha256=sha(clean/"manuscript.pdf"),
                 fresh_directory=fresh,build_uses_git=bool(git_calls),git_command_attempts=len(git_calls),all_payload_bytes_identical=True,rebuilt_products=len(products),
                 clean_validation=read(clean/"validation/VALIDATION.json")["total"],fresh_serial_wolfram=diagnostics,
                 pool=read(Path(os.environ["S11C_POOLED_GUARD_MANIFEST"]))["pool"],checks=checks,total=len(checks),passed=True)
        out["guard_unit"]=read(Path(os.environ["S11C_POOLED_GUARD_MANIFEST"]))["unit"]
        write(Path(os.environ["S11C_POOLED_GUARD_MANIFEST"]).parent/"rebuild-result.json",out)
        print("Standalone checks passed",len(checks),"regenerated products",len(products))
if __name__=="__main__":
    main()

