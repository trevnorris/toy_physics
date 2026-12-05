"""Rebuild every generated science product in the extracted package."""
import subprocess
import sys
from common import ROOT,guard
def main():
    guard()
    for args in (["species_scaling.py"],["paired.py"],["typeset.py"],["catalog.py"],["visual.py","--record"],["validate_package.py"]):
        subprocess.run([sys.executable,"-B",*args],check=True,cwd=ROOT)
if __name__=="__main__":main()
