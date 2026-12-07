"""Local dependency hook. Retry only a pre-admission race, never an admitted workload."""
from pathlib import Path
import json
import subprocess
import sys
import time
RUN=Path("_scratch/s11c/model-m-stage1c")
def finished(name):
    outcome=RUN/name/"outcome.json"
    while not outcome.is_file():time.sleep(8)
    if json.loads(outcome.read_text())["exitCode"]:raise RuntimeError(name)
def launch(job,script,args=(),cap=2):
    directory=RUN/job;log=RUN/(job+".log")
    while True:
        if (directory/"invocation.json").is_file():
            finished(job);return
        if log.exists():
            txt=log.read_text()
            if not any(x in txt for x in ["aggregate worker budget exhausted","live service has no verifiable cgroup","no unreserved physical CPU available","no unreserved job slot","no available job slot","FileNotFoundError: [Errno 2] No such file or directory: '/sys/fs/cgroup","process vanished","all pooled job slots","no free pooled job slot","vanished during","live unit lacks"]):
                if not txt.strip():time.sleep(3);continue
                raise RuntimeError(txt[-800:])
            # Keep the admission trace. There is no command receipt or physics output.
            serial=len(list(RUN.glob(job+".refusal-*")))
            log.rename(RUN/(job+".refusal-"+str(serial)))
            if directory.exists():
                if list(directory.iterdir()):raise RuntimeError("nonempty admission directory")
                directory.rename(RUN/(job+".empty-"+str(serial)))
            time.sleep(6)
        try:
            output=log.open("x")
        except FileExistsError:
            time.sleep(2)
            continue
        with output as f:
            result=subprocess.run(["python3","scripts/s11c_guarded_run.py","--pool","model-m-stage1c",
                "--memory-gib",str(cap),"--log-directory",str(directory),"--","/usr/bin/python3","-B",
                "software/stage1_solver/scripts/"+script,*map(str,args)],stdout=f,stderr=f)
        if result.returncode==0:return
        if (directory/"invocation.json").is_file():raise RuntimeError(job)
if __name__=="__main__":
    from concurrent.futures import ThreadPoolExecutor
    if sys.argv[1]=="gauge":
        ids=[4,*range(10,44)]
        with ThreadPoolExecutor(max_workers=3) as p:
            list(p.map(lambda i:launch("gauge-%02d"%i,"m1c_generate.py",[i]),ids))
