"""Paper 6A file identities and guarded execution contract."""
from pathlib import Path
import hashlib
import json
import os

ROOT = Path(__file__).resolve().parent
BASE = "48e02eba3ca95a7bcacc6246d93444b3f1b6e01c"
PINS = {"A1":"276c43ad0232b651320075a1adbc07dbc217f2cd","A3a":"6fd552fb86eb95f0fe6a75208c0d1529919185f3"}
def require(ok, detail):
    if not ok:
        raise ValueError(detail)
def read(path):
    return json.loads(Path(path).read_bytes())
def write(path, value):
    path=Path(path)
    path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(json.dumps(value,indent=2,ensure_ascii=False,allow_nan=False)+"\n")
def sha(path):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()
def guard():
    folder=Path(os.environ["S11C_POOLED_GUARD_MANIFEST"]).parent
    rec=read(folder/"invocation.json")
    require(rec["pool"]=="paper6a-stability" and rec["tasksMax"]==64 and rec["swapMax"]==rec["seconds"]==0 and rec["wallDeadlineSeconds"] is None and rec["inactivityDeadlineSeconds"] is None,"guard settings")
    return folder
def rows(name):
    return [json.loads(line) for line in (ROOT/"evidence"/"A3a"/(name+".jsonl")).read_bytes().splitlines()]

def item(path):
    return dict(path=path.relative_to(ROOT).as_posix(),bytes=path.stat().st_size,sha256=sha(path))
