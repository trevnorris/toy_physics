"""Compile without ambient aux files and check the final diagnostics."""
import os
import re
import shutil
import subprocess
import tempfile
from pathlib import Path
from common import ROOT, guard, require, write
def main():
    guard()
    (ROOT/"validation").mkdir(exist_ok=True)
    env={**os.environ,"SOURCE_DATE_EPOCH":"1796428800","FORCE_SOURCE_DATE":"1","TZ":"UTC","LC_ALL":"C"}
    with tempfile.TemporaryDirectory(prefix="paper6a-tex-") as td:
        d=Path(td)
        for name in ["manuscript.tex","appendices.tex","numbers.tex","references.bib"]:
            shutil.copyfile(ROOT/name,d/name)
        shutil.copytree(ROOT/"figures",d/"figures")
        latex=["pdflatex","-interaction=nonstopmode","-halt-on-error","-file-line-error","manuscript.tex"]
        for cmd in [latex,["bibtex","manuscript"],latex,latex]:
            p=subprocess.run(cmd,cwd=d,env=env,capture_output=True,text=True)
            require(p.returncode==0,p.stdout[-2600:]+p.stderr[-300:])
        (ROOT/"build").mkdir(exist_ok=True)
        logs={}
        for ext in ["log","blg"]:
            p=d/("manuscript."+ext)
            shutil.copyfile(p,ROOT/"build"/p.name)
            logs[ext]=[l for l in p.read_text(errors="replace").splitlines() if re.search(r'(?i)\bwarning(?:--|:)|^warning\b(?!\$)|overfull \\[hv]box|underfull \\[hv]box|missing character|undefined (references|citations)',l)]
        require(not any(logs.values()),logs)
        shutil.copyfile(d/"manuscript.pdf",ROOT/"manuscript.pdf")
        info=subprocess.check_output(["pdfinfo",str(ROOT/"manuscript.pdf")],env=env,text=True)
        write(ROOT/"validation/TYPESET_CHECK.json",dict(final_pass=True,latex_diagnostics=logs["log"],bibtex_diagnostics=logs["blg"],log_sha256=__import__("hashlib").sha256((d/"manuscript.log").read_bytes()).hexdigest(),blg_sha256=__import__("hashlib").sha256((d/"manuscript.blg").read_bytes()).hexdigest()))
        write(ROOT/"build/BUILD_RESULT.json",dict(pages=int(re.search(r'Pages:\s+(\d+)',info)[1]),diagnostics=logs,
              figures=len(list((ROOT/"figures").glob("*.pdf"))),epoch=env["SOURCE_DATE_EPOCH"]))
if __name__=="__main__":
    main()

