"""Rebuild every scientific product from the package's pinned inputs, without Git."""
import subprocess,sys
from common import ROOT,guard
def main():
    guard()
    for args in (["scan.py"],["ridge.py"],["radial.py"],["paired.py"],["typeset.py"],["catalog.py"],["visual.py","--record"],["validate_package.py"]):
        subprocess.run([sys.executable,"-B",*args],cwd=ROOT,check=True)
if __name__=="__main__":main()
