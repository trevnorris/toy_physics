"""Rebuild the precise archive under test in a new directory with Git intercepted."""
import argparse
import hashlib
import os
from pathlib import Path,PurePosixPath
import shutil
import subprocess
import sys
import tempfile
from zipfile import ZipFile
from common import ROOT,guard,read,write,sha,require

def main():
    folder=guard()
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument("archive",type=Path)
    archive=parser.parse_args().archive.resolve()
    with tempfile.TemporaryDirectory(prefix="stability-rebuild-") as temp:
        parent=Path(temp);fresh=parent/"extracted";fresh.mkdir();started_empty=not any(fresh.iterdir())
        sentinel=parent/"bin";sentinel.mkdir()
        marker=parent/"git-invoked"
        (sentinel/"git").write_text('#!/bin/sh\nprintf "git\\n" >> "$STABILITY_GIT_PROBE"\nexit 126\n')
        (sentinel/"git").chmod(0o755)
        env={k:v for k,v in os.environ.items() if not k.startswith("GIT_")}
        env.update(PATH=str(sentinel)+os.pathsep+env["PATH"],STABILITY_GIT_PROBE=str(marker),GIT_CEILING_DIRECTORIES=temp,PYTHONDONTWRITEBYTECODE="1",LC_ALL="C",TZ="UTC")
        require(shutil.which("git",path=env["PATH"])==str(sentinel/"git"),"sentinel")
        with ZipFile(archive) as z:
            names=z.namelist();require(len(set(names))==len(names) and z.testzip() is None,"safe archive")
            for n in names:
                p=PurePosixPath(n)
                require(not p.is_absolute() and ".." not in p.parts and ".git" not in p.parts and p.as_posix()==n and z.getinfo(n).external_attr>>16==0o100644,n)
                dest=fresh/n;dest.parent.mkdir(parents=True,exist_ok=True);dest.write_bytes(z.read(n))
        deposit=(fresh/"SHA256SUMS").exists()
        if deposit:
            sums={v[1]:v[0] for v in (line.split("  ",1) for line in (fresh/"SHA256SUMS").read_text().splitlines())}
            require(set(sums)==set(names)-{"SHA256SUMS"} and all(sha(fresh/n)==h for n,h in sums.items()),"deposit members")
        index=read(fresh/"OUTPUT_HASHES.json")
        expected=read(ROOT/"release/RELEASE.json")
        require(sha(fresh/"OUTPUT_HASHES.json")==expected["output_hashes_sha256"],"science index")
        if not deposit:require(sha(archive)==expected["sha256"] and set(names)==set(index["sha256"])|{"OUTPUT_HASHES.json"},"science ZIP")
        require(all(sha(fresh/n)==h for n,h in index["sha256"].items()),"extraction digests")
        for n in index["rebuilt"]:(fresh/n).unlink()
        require(started_empty and all(not (fresh/n).exists() for n in index["rebuilt"]),"products removed")
        for cmd in (["reproduce.py"],["validate_package.py","--hashes"],["pack_release.py","core"]):
            subprocess.run([sys.executable,"-B",*cmd],check=True,cwd=fresh,env=env)
        regenerated=sha(fresh/"release"/expected["archive"])
        require(regenerated==expected["sha256"] and sha(fresh/"manuscript.pdf")==expected["manuscript_sha256"],"byte-identical clean scientific archive")
        if deposit:
            subprocess.run([sys.executable,"-B","pack_release.py","zenodo"],check=True,cwd=fresh,env=env)
            require(sha(fresh/"release/paper6a-zenodo.zip")==sha(archive),"deterministic deposit")
        git_calls=marker.read_text().splitlines() if marker.exists() else []
        require(not git_calls and not list(fresh.rglob(".git")),"Git access")
        pair=read(fresh/"results/paired.json")
        require(pair["kernel_messages"]==pair["marker_lines"]==0,"accepted kernel")
        write(folder/"standalone.json",dict(passed=True,mode="zenodo" if deposit else "science",archive=archive.name,sha256=sha(archive),
            scientific_sha256=regenerated,manuscript_sha256=sha(fresh/"manuscript.pdf"),extracted=len(names),indexed=len(index["sha256"]),
            byte_identical_products=len(index["rebuilt"]),package_checks=read(fresh/"validation/VALIDATION.json")["total"],
            git_invocations=len(git_calls),fresh_directory=started_empty,kernel_messages=pair["kernel_messages"],marker_lines=pair["marker_lines"]))
if __name__=="__main__":main()
