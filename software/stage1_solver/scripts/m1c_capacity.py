"""Use idle guarded CPU allocations once the gauge ensembles and dual source measurements finish."""
from concurrent.futures import ThreadPoolExecutor
from m1c_dispatch import launch,finished
def take(task):
    i,k=task
    finished(f"links-{i:02d}")
    launch(f"{k}-{i:02d}","m1c_modes.py",[i,k],4)
if __name__=="__main__":
    finished("exterior-summary")
    jobs=[(7,"comp"),(6,"comp"),(5,"comp"),(4,"comp")]
    jobs.extend((i,k) for i in reversed(range(8,24)) for k in ("raw","comp"))
    with ThreadPoolExecutor(max_workers=4) as p:list(p.map(take,jobs))
