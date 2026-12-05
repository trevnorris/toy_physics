"""Deterministic files and the publication's execution contract."""
from pathlib import Path
import hashlib
import json
import os

ROOT = Path(__file__).resolve().parent
BASE = "2dfc18470a78ed4efae8b4a4350295ae62956046"
STAGES = dict(A1="276c43ad0232b651320075a1adbc07dbc217f2cd", A2="5e27d1d203c6c852937c25a1ee7c367474e8a203",
              A3a="6fd552fb86eb95f0fe6a75208c0d1529919185f3", A3b=BASE, P5="4a771f08a8b25e5ca34afe72d04b162351464671")
def require(ok, detail):
    if not ok:
        raise ValueError(detail)
def guard():
    inv = read(Path(os.environ["S11C_POOLED_GUARD_MANIFEST"]))
    require(inv["pool"] == "paper6-path-a", "Paper 6 pool required")
def read(path):
    return json.loads(Path(path).read_bytes())
def write(path, data):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data, indent=2, ensure_ascii=False, allow_nan=False)+"\n")
def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def item(path):
    return dict(path=path.relative_to(ROOT).as_posix(), bytes=path.stat().st_size, sha256=sha(path))
def rows(stage, name):
    return [json.loads(line) for line in (ROOT/"evidence"/stage/(name+".jsonl")).read_bytes().splitlines()]

