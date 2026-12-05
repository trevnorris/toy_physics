"""Schedule independent fixed-grid partitions once, within the pooled guard."""
import concurrent.futures
import json
import sys
from pathlib import Path
from path_a_stage3_a3a_common import PREFIX,ROOT,SCRATCH
from path_a_stage3_a3a_launch import launch
jobs=[]
for n in ("2","3"):
    for group,parts in (("heavy",("0","m1d2","1d12","1d6")),("bilayer",("0p1","0p01")),("composite",("PathB","Mix1","Mix2"))):
        for part in parts:
            if (group,n,part)!=("heavy","2","0"):
                jobs.append((group,n,part))
jobs.extend(("PT","2",nu) for nu in ("1","2","3"))
def work(job):
    cmd=[sys.executable,"-B","software/stage1_solver/tools/"+PREFIX+"_census.py",*job]
    launch("grid_"+"_".join(job),cmd)
with concurrent.futures.ThreadPoolExecutor(max_workers=6) as pool:
    futures={pool.submit(work,j):j for j in jobs}
    with (SCRATCH/(PREFIX+"_grid_jobs.jsonl")).open("x") as f:
        for future in concurrent.futures.as_completed(futures):
            exc=future.exception()
            print(json.dumps({"partition":futures[future],"error":str(exc) if exc else None}),file=f,flush=True)
