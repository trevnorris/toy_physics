"""Compile on the target Linux VM, verify immutable inputs, and resume independent local workers."""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import fcntl
import os
from pathlib import Path
import subprocess
from m1c_ext_worker import (CONTROLS,HERE,ROOT,implementation,manifest_rows,read_json,
                            require,run,sha,valid_file)

PARENT_SHA="53076de1efbbb1049286c567bab8c8193c3617e86765eae401a91cdeaa0c7843"

def verify_inputs(root,rows):
    parent=root/"research/pde_ledger_v3/_measurements/model_m_stage1c.json"
    require(sha(parent)==PARENT_SHA,"immutable parent manifest hash")
    sealed=read_json(parent)["sha256"]
    unique={}
    for r in rows:
        path=r["links_relpath"]
        require(sealed[path]==r["links_sha256"],"shard disagrees with audited source")
        unique[path]=r["links_sha256"]
    require(len(unique)==16,"input count")
    for path,expected in unique.items():require(sha(root/path)==expected,path)

def build(area,compiler):
    area.mkdir(parents=True,exist_ok=True)
    env=dict(os.environ,TMPDIR=str(area),TMP=str(area),TEMP=str(area))
    target=area/f"m1c_ext_solve-{sha(HERE/'m1c_ext_solve.cpp')[:16]}"
    # Each invocation compiles for its actual host. Running processes keep their open executable.
    with (area/"compiler.lock").open("a") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        partial=area/f".binary-{os.getpid()}"
        try:
            subprocess.run([compiler,"-O3","-std=c++17","-march=native","-fcx-limited-range",
                    str(HERE/"m1c_ext_solve.cpp"),"-o",str(partial)],env=env,check=True)
            os.replace(partial,target)
        finally:partial.unlink(missing_ok=True)
    return target

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root",type=Path,default=ROOT)
    parser.add_argument("--manifest",type=Path)
    parser.add_argument("--out-dir",type=Path,required=True)
    parser.add_argument("--workers",type=int,required=True)
    parser.add_argument("--build-dir",type=Path)
    parser.add_argument("--compiler",default="g++")
    parser.add_argument("--verify-only",action="store_true",help="Verify inputs and completed shards without launching any solve")
    args=parser.parse_args()
    require(args.workers>0,"--workers must be positive")
    root=args.root.resolve();out=args.out_dir.resolve()
    rows=manifest_rows(args.manifest or root/CONTROLS/"shards.json")
    verify_inputs(root,rows)
    sources=implementation()
    def dest(r):return out/f"shard_{r['shard_id']:03d}.json"
    pending=[r for r in rows if not valid_file(dest(r),r,sources)]
    print(f"16 verified gauge inputs; {len(rows)-len(pending)} complete; {len(pending)} pending",flush=True)
    if args.verify_only:return
    out.mkdir(parents=True,exist_ok=True)
    if pending:
        binary=build((args.build_dir or root/"_scratch/m1c_ext_cloud").resolve(),args.compiler)
        with ProcessPoolExecutor(max_workers=min(len(pending),args.workers)) as pool:
            tasks={pool.submit(run,r,root,binary,dest(r)):r["shard_id"] for r in pending}
            for future in as_completed(tasks):
                print(f"shard {tasks[future]:03d} {future.result()}",flush=True)
    checks=[]
    for r in rows:
        path=dest(r);require(valid_file(path,r,sources),f"final shard verification {path}")
        checks.append(sha(path)+"  "+path.name+"\n")
    tmp=out/f".sha256sums-{os.getpid()}"
    tmp.write_text("".join(checks));os.replace(tmp,out/"sha256sums.txt")
if __name__=="__main__":main()
