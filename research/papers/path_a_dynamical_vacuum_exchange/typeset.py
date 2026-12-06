"""Typeset the article and rasterize the complete page set for inspection."""
import subprocess
import sys
from common import ROOT,guard
def main():
    guard()
    for script in ("tables.py","figures.py","build_paper.py","visual.py"):
        subprocess.run([sys.executable,"-B",script],cwd=ROOT,check=True)
if __name__=="__main__":main()
