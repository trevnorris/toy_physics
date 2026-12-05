"""Reader-facing verification from an extracted Zenodo deposit, including paired regeneration."""
from pathlib import Path
import os
import subprocess
import sys
import tempfile
from audit import audit
from support import HERE,PAPER,guard,digest,read,require,write

def main():
    logs=guard()
    top=HERE.parent
    sums=(top/"SHA256SUMS").read_text().splitlines()
    for line in sums:
        wanted,name=line.split("  ",1)
        require(digest(top/name)==wanted,"deposit hash "+name)
    results=audit();require(results==read(HERE/"AUDIT.json"),"recipe audit changed")
    env=dict(os.environ,PYTHONDONTWRITEBYTECODE="1");env.pop("PYTHONPATH",None)
    with tempfile.TemporaryDirectory(prefix="paper6-derivations-") as tmp:
        outfile=Path(tmp)/"analytic.json"
        subprocess.run([sys.executable,"-B",str(HERE/"derive.py"),"--json",str(outfile)],env=env,cwd=tmp,check=True)
        require(digest(outfile)==digest(HERE/"ANALYTIC_RESULTS.json"),"analytic checks changed")
    subprocess.run([sys.executable,"-B","standalone_check.py"],cwd=PAPER,env=env,check=True)
    clean=read(logs/"rebuild-result.json")
    require(clean["all_payload_bytes_identical"] and clean["passed"] and clean["fresh_directory"] and not clean["build_uses_git"],"publication regeneration")
    require(all(x["kernel_messages"]==x["marker_lines"]==0 for x in clean["fresh_serial_wolfram"].values()),"kernel diagnostics")
    write(logs/"reader-rebuild.json",dict(deposit_checksums_sha256=digest(top/"SHA256SUMS"),checked_members=len(sums),source_audit=results,
          analytic=read(HERE/"ANALYTIC_RESULTS.json"),publication_pdf_sha256=clean["manuscript_sha256"],publication_tests=clean["clean_validation"],
          standalone_checks=clean["total"],rebuilt_products=clean["rebuilt_products"],fresh_serial_wolfram=clean["fresh_serial_wolfram"],
          fresh_directory=clean["fresh_directory"],git_command_attempts=clean["git_command_attempts"],guard_unit=clean["guard_unit"]))
if __name__=="__main__":main()
