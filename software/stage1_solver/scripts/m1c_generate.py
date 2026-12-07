"""Generate one new ensemble, recording exact preparation and geometry."""
import subprocess
import sys
from m1c_common import DATA,RUN,ensembles,save
if __name__=="__main__":
    case=ensembles()[int(sys.argv[1])]
    folder=DATA/case["name"];folder.mkdir(exist_ok=False)
    save(folder/"input.json",case)
    args=[case[k] for k in ("lt","ls","lw","lo","hi","h","winding","burn","samples","stride","seed")]
    subprocess.run([str(RUN/"mc"),case["kind"],str(folder),*map(str,args)],check=True)
