"""Reserve still-unstarted partitions in their original guard slots with the faster Cauchy bound."""
import concurrent.futures
import json
import sys
from path_a_stage3_a3a_common import PREFIX,ROOT,SCRATCH
from path_a_stage3_a3a_launch import launch
parts=[]
for n in ("2","3"):
    for g,keys in (("heavy",("0","m1d2","1d12","1d6")),("bilayer",("0p1","0p01")),("composite",("PathB","Mix1","Mix2"))):
        parts.extend((g,n,x) for x in keys)
parts.extend(("PT","2",x) for x in ("1","2","3"))
def reserve(job):
    if job==("heavy","2","0"):return
    name="grid_"+"_".join(job)
    if (SCRATCH/(PREFIX+"_"+name+"_pin.json")).exists():return
    try:
        launch(name,[sys.executable,"-B","software/stage1_solver/tools/"+PREFIX+"_fast_census.py",*job])
    except FileExistsError:
        return
with concurrent.futures.ThreadPoolExecutor(max_workers=len(parts)) as queue:
    futures={queue.submit(reserve,job):job for job in parts}
    with (SCRATCH/(PREFIX+"_pending_jobs.jsonl")).open("x") as f:
        for future in concurrent.futures.as_completed(futures):
            e=future.exception()
            print(json.dumps(dict(partition=futures[future],error=str(e) if e else None)),file=f,flush=True)
