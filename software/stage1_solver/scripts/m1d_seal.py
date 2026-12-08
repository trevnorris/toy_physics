"""Seal scientific inputs and artifacts, or independently read back the sealed inventory."""
import argparse
import ast
import csv
from datetime import datetime, timedelta
import hashlib
import json
from pathlib import Path
import re
import subprocess
from urllib.parse import urlsplit

from m1d_wall import MEAS, OUT, ROOT

LOCK="b45e46fa42423397458929b939d3ab4136ee9a15"
PREVIOUS="a7e87f8c927fe886a09e7563422e97d81692ddbe"
MANIFEST=MEAS/"model_m_stage1d.json"
DIGEST=MANIFEST.with_suffix(".sha256")
SCRIPT=Path(__file__).resolve().parent
REPORT=SCRIPT.parent/"reports"
SCRATCH=ROOT/"_scratch/s11c/model_m_stage1d"
PARENTS={
    "stage1_m1":"0d0ae8764b59b3b738ab9d4f86f46b50972b5c027f669ceb06bbd909ffea5f03",
    "stage1b_pilot":"9ab91ebfaeec7cf8b8fff8f0bcf43848da7db959528965eaa3371273ba30c81c",
    "stage1c":"53076de1efbbb1049286c567bab8c8193c3617e86765eae401a91cdeaa0c7843",
    "stage1c_ext":"a5d4b7ff3d4e24872f7ccf590fdcbbdfcc0c7257b9d1682c42fe8615682625c2",
}
INPUTS={
    "stage1_m1":["classical_geometry.json"],
    "stage1b_pilot":["scalar_bessel.csv","wilson_pressure.csv"],
    "stage1c":["stiffness_scaling.csv","thickness.csv"],
    "stage1c_ext":["meanfield.json","sources.json","shard_results.tar.zst","phase2/velocities.csv"]
}
PAYLOADS=set("""BI_equilibria.csv UV_bag.csv anisotropy.csv anisotropy_limits.csv cone.csv endpoint_tension.csv
monopoles.csv paired_inference.csv paired_ratios.csv pinning.csv production_stencil.csv radion_bounds.csv
response_sympy.json response_wolfram.json scales.json species.csv sympy.json torsion_curve.csv velocities.csv
wall.csv wall_quadrature.csv wolfram.json""".split())


def require(condition,label):
    if not condition:
        raise RuntimeError(label)


def git(*args):
    return subprocess.check_output(["git",*args],cwd=ROOT)


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def read(path):
    return json.loads(path.read_text())


def rel(path):
    return str(path.relative_to(ROOT))


def input_hashes():
    inputs={}
    for name,pin in PARENTS.items():
        pm=MEAS/f"model_m_{name}.json"
        require(sha(pm)==pin,str(pm))
        entries=read(pm)["sha256"]
        files=[MEAS/f"model_m_{name}_data"/p for p in INPUTS[name]]
        if name=="stage1c_ext":
            files.extend(SCRIPT/p for p in ("m1c_ext_controls.py","m1c_ext_solve.cpp","m1c_ext_worker.py"))
            require(read(pm)["parent_sha256"]==PARENTS["stage1c"],"parent chain")
        for path in files:
            actual=sha(path)
            require(actual==entries[rel(path)],str(path))
            inputs[rel(path)]=actual
        inputs[rel(pm)]=pin
    for path in (ROOT/"scripts/s11c_guarded_run.py",ROOT/"research/papers/path_a_induced_gravity_stability/README.md",
                 *[REPORT/(p+".md") for p in ("model_m_stage1_m1_methods","model_m_stage1b_pilot","model_m_stage1b_pilot_methods",
                     "model_m_stage1c_methods","model_m_stage1c_ext_methods","model_m_stage1c_ext_opus_review_r1")]):
        require(hashlib.sha256(git("show",f"{LOCK}:{rel(path)}")).hexdigest()==sha(path),f"pinned source {path}")
        inputs[rel(path)]=sha(path)
    return dict(sorted(inputs.items()))


def links(docs,allow_future=False):
    checked=0
    for doc in docs:
        for target in re.findall(r'!?\[[^\]]*\]\(([^)]+)\)',doc.read_text()):
            if urlsplit(target).scheme or target.startswith("#"):
                continue
            path=(doc.parent/target.split("#")[0]).resolve()
            require(path.exists() or (allow_future and path==MANIFEST),f"broken link {target}")
            checked+=1
    return checked


def git_checks(paths):
    result=subprocess.run(["git","check-ignore","--no-index","--",*[rel(p) for p in paths]],cwd=ROOT,
                          capture_output=True,check=False)
    require(result.returncode==1 and not result.stdout,"ignored indexed file")
    for path in paths:
        attr=git("check-attr","annex.largefiles","--",rel(path)).decode().strip().split(": ")[-1]
        require(attr==("anything" if path.parent==OUT else "nothing"),f"annex attributes {path}")


def guards():
    # Only aggregate scientific checks enter the seal. Raw receipts stay in scratch.
    names="""wall wall_ivp_seed lattice sympy sympy_factored wolfram response_wolfram response_exact_trial
             response_sympy scales production_stencil reports wall_quadrature refined_tables""".split()
    failed={"wall","sympy","response_wolfram"}
    intervals=[]
    historical=0
    for name in names:
        run=SCRATCH/name
        spec=read(run/"invocation.json")
        require(spec["swapMax"]==0 and spec["wallDeadlineSeconds"] is None and spec["inactivityDeadlineSeconds"] is None,name)
        limits=read(run/"limit-validation.json")
        require(limits["verified"] and limits["actual"]["memory.swap.max"]=="0",name)
        require(read(run/"duration-validation.json")["verified"],name)
        for line in (run/"resource-samples.jsonl").read_text().splitlines():
            require(int(json.loads(line)["memory.swap.current"])==0,name)
        outcome=read(run/"outcome.json")
        require((outcome["exitCode"]!=0)==(name in failed) and outcome["limitsVerified"],name)
        if "/usr/local/bin/math" in spec["command"]:
            require(spec["tasksMax"]==64 and limits["actual"]["pids.max"]=="64",name)
            start=datetime.fromisoformat(spec["startedUtc"])
            intervals.append((start,start+timedelta(seconds=outcome["wallSeconds"])))
            count=sum("::" in line for file in ("stdout","stderr") for line in (run/file).read_text().splitlines())
            if name not in failed:
                require(count==0,"accepted kernel transcript")
            historical+=count
    intervals.sort()
    require(all(a[1]<b[0] for a,b in zip(intervals,intervals[1:])),"kernel serialization")
    require(historical==4,"historical message record")
    return historical


def science():
    core=read(OUT/"wolfram.json")
    extra=read(OUT/"response_wolfram.json")
    n=0
    for base,wl in (("sympy",core),("response_sympy",extra)):
        py=read(OUT/(base+".json"))
        require(not wl["kernelMessages"] and set(py)==set(wl["identities"]),base)
        for key,r in py.items():
            require(r["residual"]==wl["identities"][key]["residual"]=="0",key)
        n+=len(py)
    def rows(file):
        with (OUT/(file+".csv")).open() as f:
            return list(csv.DictReader(f))
    cone=rows("cone")
    for r in core["free"]:
        ref=next(row for row in cone if row["preparation"]=="free" and int(row["H"])==r["H"] and float(row["m_out"])==r["m_out"])
        require(abs(float(ref["velocity"])-r["velocity"])<1e-11,"independent free eigenvalues")
    for row,wl,q in zip(rows("wall"),extra["partner_shooting"],rows("wall_quadrature"),strict=True):
        require(float(row["epsilon"])==wl["epsilon"]==float(q["epsilon"]),"wall keys")
        require(abs(float(row["m_b_over_m"])-wl["mass"])<1e-9 and float(q["profile_coordinate_max_error"])<1e-48,"wall refinement")
    pair=rows("paired_inference")
    ratios=rows("paired_ratios")
    require(len({(r["beta"],r["H"],r["rep"]) for r in ratios})==16 and len(ratios)==192 and len(pair)==48,"paired coverage")
    require(len(rows("production_stencil"))==18 and len(rows("monopoles"))==12 and len(rows("radion_bounds"))==60,"grid coverage")
    return n


def artifacts():
    require(set(p.name for p in OUT.iterdir())==PAYLOADS,"unexpected measurement payload")
    scripts=sorted(SCRIPT.glob("m1d_*.py"))
    for script in scripts:
        require(not any(isinstance(node,ast.Assert) for node in ast.walk(ast.parse(script.read_text()))),str(script))
    wl=SCRIPT/"m1d_wolfram.wl"
    require(not re.search(r"\b(?:Off|Quiet|Check)\s*\[",wl.read_text()),"kernel suppression")
    docs=[REPORT/"model_m_stage1d.md",REPORT/"model_m_stage1d_methods.md"]
    fig=REPORT/"figures/model_m_stage1d.png"
    require(fig.read_bytes()[:8]==bytes.fromhex("89504e470d0a1a0a"),"figure")
    return sorted([*scripts,wl,*docs,fig,*OUT.iterdir()]),docs


def verify(files,docs,check_index):
    seal=read(MANIFEST)
    require(DIGEST.read_text()==f"{sha(MANIFEST)}  {MANIFEST.name}\n","manifest digest")
    require(seal["sha256"]=={rel(p):sha(p) for p in files},"payload hashes")
    require(seal["inputs_sha256"]==input_hashes(),"input hashes")
    require(seal["checks"]["local_links"]==links(docs),"link count")
    require(seal["checks"]["paired_CAS_identities"]==science(),"scientific checks")
    git_checks([*files,MANIFEST,DIGEST])
    if check_index:
        for path in [*files,MANIFEST,DIGEST]:
            entry=git("show",":"+rel(path))
            if path.parent==OUT:
                expected=hashlib.md5(path.read_bytes()).hexdigest()
                require(b"/annex/objects/" in entry and expected.encode() in entry,"annex index "+str(path))
            else:
                require(hashlib.sha256(entry).hexdigest()==sha(path),"git index "+str(path))
    print(sha(MANIFEST),len(files),"payloads",links(docs),"links")


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify-staged",action="store_true")
    args=parser.parse_args()
    require(git("rev-parse","HEAD").decode().strip()==LOCK and git("rev-parse","HEAD^").decode().strip()==PREVIOUS
            and git("symbolic-ref","--short","HEAD").decode().strip()=="master","baseline")
    files,docs=artifacts()
    if args.verify_staged:
        verify(files,docs,True)
        return
    require(not MANIFEST.exists() and not DIGEST.exists(),"seal already exists")
    git_checks([*files,MANIFEST,DIGEST])
    count=science()
    historical=guards()
    seal=dict(schema="model-m-stage1d/1",branch="master",lock=LOCK,checkpoint_parent=PREVIOUS,
              parent_manifest=rel(MEAS/"model_m_stage1c_ext.json"),parent_sha256=PARENTS["stage1c_ext"],
              stage1c_parent_manifest=rel(MEAS/"model_m_stage1c.json"),stage1c_parent_sha256=PARENTS["stage1c"],
              status="Scientific outputs verified. Historical all-attempt zero-message gate failed. Pending independent blind review.",
              assumptions=["Open exterior for the decay integral, compact slab for the Wilson and endpoint tests.",
                           "Finite-step Euclidean ratios proxy for speed; physical pole residues undetermined.",
                           "Radion anchors, core growth laws and universal metric response are conditional.",
                           "The fixed crossing score is a dilute straight-sheet diagnostic."],
              checks=dict(paired_CAS_identities=count,accepted_wolfram_messages=0,historical_wolfram_messages=historical,
                          python_bare_asserts=0,wolfram_suppressions=0,observed_swap_bytes=0,ignored_payloads=0,
                          broken_local_links=0,local_links=links(docs,True),new_5D_Monte_Carlo=0),
              inputs_sha256=input_hashes(),sha256={rel(p):sha(p) for p in files})
    MANIFEST.write_text(json.dumps(seal,indent=2)+"\n")
    DIGEST.write_text(f"{sha(MANIFEST)}  {MANIFEST.name}\n")
    verify(files,docs,False)


if __name__=="__main__":
    main()
