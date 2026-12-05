"""Bind the independently inspected pages and the completed production records."""
import subprocess
import sys
from common import ROOT, guard

if __name__=="__main__":
    guard()
    for command in [["capture_history.py"],["numerical_inputs.py"],["catalog.py"],["visual.py","--record"],["validate_package.py"],["pack_release.py"]]:
        subprocess.run([sys.executable,"-B",str(ROOT/command[0]),*command[1:]],cwd=ROOT,check=True)

