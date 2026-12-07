"""Compile pinned Stage M1c C++ sources."""
import subprocess
from m1c_common import RUN,SCRIPTS
for source,out,extra in [("m1c_mc.cpp","mc",[]),("../tools/model_m_stage1b_pilot_dirac.cpp","dirac.so",["-shared","-fPIC"])]:
    subprocess.run(["g++","-O3","-march=native","-fno-math-errno","-fcx-limited-range","-std=c++17",*extra,str(SCRIPTS/source),"-o",str(RUN/out)],check=True)
