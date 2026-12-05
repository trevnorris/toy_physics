"""Publication build entry point. All subprocesses inherit the pooled guard."""
import subprocess
import sys
from common import ROOT, guard
if __name__=="__main__":
    guard()
    for name in ["prepare_numbers.py","render_figures.py","build_paper.py","visual.py"]:
        subprocess.run([sys.executable,"-B",str(ROOT/name)],check=True,cwd=ROOT)

