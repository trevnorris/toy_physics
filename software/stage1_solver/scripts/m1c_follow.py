"""Wake on pre-admission refusals in dependent lanes. Completed or admitted jobs are never relaunched."""
import time
from concurrent.futures import ThreadPoolExecutor
from m1c_dispatch import RUN,finished,launch
def repair(lane, items):
    takeover=False
    for job,dependency,script,args,cap in items:
        finished(dependency)
        while True:
            folder=RUN/job;log=RUN/(job+".log")
            if (folder/"invocation.json").is_file():
                finished(job);break
            if log.is_file() and "RuntimeError:" in log.read_text():
                takeover=True
            if takeover:
                launch(job,script,args,cap);break
            time.sleep(7)
def main():
    audit=[("links-%02d"%i,"gauge-%02d"%i,"m1c_audit_links.py",[i],2) for i in range(44)]
    jobs=[(i,"comp") for i in range(8)]+[(i,k) for i in range(8,24) for k in ("comp","raw")]
    def block(arr):
        return [(f"{k}-{i:02d}",f"links-{i:02d}","m1c_modes.py",[i,k],4) for i,k in arr]
    with ThreadPoolExecutor(max_workers=3) as p:
        runs=[p.submit(repair,"audit",audit),p.submit(repair,"early",block(jobs[:20])),
              p.submit(repair,"late",block(jobs[20:]))]
        for f in runs:f.result()
if __name__=="__main__":main()
