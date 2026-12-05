"""Local paths and checks shared by the supplement and the deposit test."""
import hashlib
import json
import os
from pathlib import Path

HERE=Path(__file__).resolve().parent
PAPER=HERE.parent if (HERE.parent/"manuscript.pdf").is_file() else HERE.parent/"paper"
def read(path):
    return json.loads(path.read_bytes())
def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()
def write(path,obj):
    path.write_text(json.dumps(obj,indent=2,ensure_ascii=False,allow_nan=False)+"\n")
def require(ok,message):
    if not ok:
        raise ValueError(message)
def guard():
    name=os.environ.get("S11C_POOLED_GUARD_MANIFEST")
    require(name,"Use the Paper 6 guard command in README.md")
    inv=read(Path(name))
    require(inv["pool"]=="paper6-path-a" and inv["swapMax"]==0 and inv["tasksMax"]==64 and inv["seconds"]==0
            and inv["wallDeadlineSeconds"] is None and inv["inactivityDeadlineSeconds"] is None,"guard settings")
    return Path(name).parent
