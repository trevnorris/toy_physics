"""Paper 6B file identities and guarded execution contract."""
from pathlib import Path
import hashlib
import json
import os

ROOT = Path(__file__).resolve().parent
BASE = "b296c8260e5b27d7c8956d614fff0b1f3e82facb"
PINS = {"A2":"5e27d1d203c6c852937c25a1ee7c367474e8a203","A3b":"2dfc18470a78ed4efae8b4a4350295ae62956046"}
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
    require(rec["pool"]=="paper6b-vacuum" and rec["tasksMax"]==64 and rec["swapMax"]==rec["seconds"]==0 and rec["wallDeadlineSeconds"] is None and rec["inactivityDeadlineSeconds"] is None,"guard settings")
    return folder
def rows(name):
    return [json.loads(line) for line in (ROOT/"evidence"/"A3a"/(name+".jsonl")).read_bytes().splitlines()]

def item(path):
    return dict(path=path.relative_to(ROOT).as_posix(),bytes=path.stat().st_size,sha256=sha(path))
