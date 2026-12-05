"""Complete offline regeneration from shipped inputs in one verified guard."""
import os
import subprocess
import sys
from common import ROOT,guard
def main():
    guard()
    for script,args in [("paired.py",[]),("bounds.py",[]),("boundary_controls.py",[]),
           ("typeset.py",[]),("numerical_inputs.py",[]),("catalog.py",[]),("visual.py",["--record"]),("validate_package.py",[])]:
        subprocess.run([sys.executable,"-B",str(ROOT/script),*args],cwd=ROOT,check=True)
if __name__=="__main__":
    main()

