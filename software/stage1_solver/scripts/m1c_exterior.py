"""Static-source ensemble with exact integral character weights on the full periodic graph."""
import subprocess
import sys
from m1c_common import DATA,SCRIPTS,RUN,ensembles
if sys.argv[1]=="build":
    subprocess.run(["g++","-O3","-march=native","-std=c++17",str(SCRIPTS/"m1c_exterior.cpp"),"-o",str(RUN/"exterior")],check=True)
else:
    i=int(sys.argv[1]);c=ensembles()[i];folder=DATA/"exterior";folder.mkdir(exist_ok=True)
    for rev in (0,1):
        path=folder/f"{c['name']}-{rev}.bin"
        if path.exists():raise RuntimeError("existing dual path")
        args=[c[k] for k in ("lt","ls","lw","lo","hi","h")]+[rev,c["seed"]+983+rev]
        subprocess.run([str(RUN/"exterior"),*map(str,args),str(path)],check=True)
