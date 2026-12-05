"""Bind visual inspection and source checks to the initial scientific release."""
import platform
import shutil
import subprocess
import sys
from importlib.metadata import version
from common import ROOT,guard,sha,write
def main():
    guard()
    write(ROOT/"validation/ENVIRONMENT.json",dict(python=sys.version,platform=platform.platform(),libraries={n:version(n) for n in ("numpy","scipy","python-flint","mpmath","sympy","matplotlib","Pillow")},
          executables={n:sha(shutil.which(n)) for n in ("wolframscript","pdflatex","bibtex","pdftoppm")},working_precision_bits=230,epoch=1796428800))
    for args in (["tables.py"],["catalog.py"],["visual.py","--record"],["validate_package.py"],["pack_release.py","core"]):
        subprocess.run([sys.executable,"-B",*args],cwd=ROOT,check=True)
if __name__=="__main__":main()
