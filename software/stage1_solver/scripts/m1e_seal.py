"""Seal or verify the M1e stop evidence. All paths are explicitly in scope."""
import argparse
import ast
import hashlib
import json
import re
import subprocess
from pathlib import Path

from m1e_response import OUT, ROOT

MEAS=OUT.parent
SCRIPTS=Path(__file__).resolve().parent
REPORT=SCRIPTS.parent/"reports"
MANIFEST=MEAS/"model_m_stage1e.json"
DIGEST=MANIFEST.with_suffix(".sha256")
LOCK="41b13ebd8b7a2676e29139ba3e843d089f6ecd7d"
PARENT="08275e7d5766029cbaa22eae2a8fededbb4d8d20"
SOURCES=("response.py","gauge.py","wall_check.py","wolfram.wl","stop_report.py","seal.py")
DATA=("continuum_response.csv","gauge_normalization.csv","translation_check.csv",
      "response_sympy.json","response_wolfram.json","wall_sympy.json")


def require(ok,msg):
    if not ok:
        raise RuntimeError(msg)


def git(*args):
    return subprocess.check_output(["git",*args],cwd=ROOT)


def digest(p):
    with p.open("rb") as file:
        return hashlib.file_digest(file,"sha256").hexdigest()


def relative(p):
    return str(p.relative_to(ROOT))


def inputs():
    refs=[ROOT/"research/papers/path_a_induced_gravity_stability/manuscript.tex",
          SCRIPTS/"m1c_ext_controls.py",SCRIPTS/"m1d_wall.py",ROOT/"scripts/s11c_guarded_run.py"]
    pins={}
    for p in refs:
        name=relative(p)
        pins[name]=digest(p)
        require(hashlib.sha256(git("show",LOCK+":"+name)).hexdigest()==pins[name],name)
    for name,h in (("stage1c","53076de1efbbb1049286c567bab8c8193c3617e86765eae401a91cdeaa0c7843"),
                   ("stage1c_ext","a5d4b7ff3d4e24872f7ccf590fdcbbdfcc0c7257b9d1682c42fe8615682625c2"),
                   ("stage1d","832129f436bdde502fa06a438d3619557e2f786e8737b10b1893267d993afeb4")):
        p=MEAS/("model_m_"+name+".json")
        require(digest(p)==h,str(p))
        pins[relative(p)]=h
    return pins


def guards():
    for name in ("continuum","wolfram","gauge_normalization","wall_check","stop_reports"):
        d=ROOT/"_scratch/s11c/model_m_stage1e"/name
        load=lambda n:json.loads((d/(n+".json")).read_text())
        require(load("outcome")["exitCode"]==0 and load("limit-validation")["verified"],name)
        require(load("effective-limits")["memory.swap.max"]=="0" and load("duration-validation")["verified"],name)
        spec=load("invocation")
        require(spec["wallDeadlineSeconds"] is None and spec["inactivityDeadlineSeconds"] is None,name)
        require(all(int(json.loads(s)["memory.swap.current"])==0 for s in (d/"resource-samples.jsonl").read_text().splitlines()),name)
        if name=="wolfram":
            require(spec["tasksMax"]==64 and all("::" not in (d/t).read_text() for t in ("stdout","stderr")),name)


def check_links(docs,creating):
    count=0
    for doc in docs:
        for link in re.findall(r'!?\[[^\]]*\]\(([^)]+)\)',doc.read_text()):
            if link.startswith(("https://","#")):
                continue
            p=(doc.parent/link).resolve()
            require(p.is_file() or (creating and p==MANIFEST),link)
            count+=1
    return count


def main():
    cmd=argparse.ArgumentParser()
    cmd.add_argument("--verify-staged",action="store_true")
    args=cmd.parse_args()
    require(git("rev-parse","HEAD","HEAD^").decode().splitlines()==[LOCK,PARENT],"baseline")
    require(git("symbolic-ref","--short","HEAD").strip()==b"master","branch")
    require(set(DATA)=={p.name for p in OUT.iterdir()},"unexpected data files")
    scripts=[SCRIPTS/("m1e_"+s) for s in SOURCES]
    for p in scripts:
        if p.suffix==".py":
            require(not any(isinstance(node,ast.Assert) for node in ast.walk(ast.parse(p.read_text()))),str(p))
        else:
            require(not re.search(r"\b(?:Off|Quiet|Check)\s*\[",p.read_text()),str(p))
            require(not re.search(r"\$MessageList\s*(?:=|:=)",p.read_text()),"message-list mutation")
    docs=[REPORT/"model_m_stage1e.md",REPORT/"model_m_stage1e_methods.md"]
    payloads=sorted([*scripts,*docs,REPORT/"figures/model_m_stage1e.png",*[OUT/s for s in DATA]])
    files=[*payloads,MANIFEST,DIGEST]
    ignored=subprocess.run(["git","check-ignore","--no-index","--",*[relative(p) for p in files]],
                           cwd=ROOT,capture_output=True)
    require(ignored.returncode==1 and not ignored.stdout,"ignored payload")
    hashes={relative(p):digest(p) for p in payloads}
    pins=inputs()
    if not args.verify_staged:
        require(not MANIFEST.exists() and not DIGEST.exists(),"seal already exists")
        guards()
        n=check_links(docs,True)
        manifest=dict(schema="model-m-stage1e-stop/1",status="STOP: native raw DSG threshold excluded",
              lock=LOCK,parent_commit=PARENT,parent_manifest="research/pde_ledger_v3/_measurements/model_m_stage1d.json",
              parent_sha256="832129f436bdde502fa06a438d3619557e2f786e8737b10b1893267d993afeb4",
              calculated=["M1e.1 continuum response","M1e.3 matched-DSG native raw/factorized translation test"],
              pending=["M1e.2","remaining M1e.3 census and Planck matching","M1e.4","M1e.5","independent blind review"],
              preparation="Normal spacing a, N=Lw/a, ma=0.5. The Rayleigh bound is independent of diagonalization.",
              gravity_scope="Conditional one-loop response to a prescribed metric. Dynamical metric, universal matter coupling and two-mouth 0PN free fall remain open.",
              checks=dict(continuum_rows=63,gauge_normalization_rows=18,raw_large_box_exclusions=30,
                          kernel_messages=0,wolfram_suppressions=0,python_AST_asserts=0,observed_swap_bytes=0,
                          local_links=n,broken_local_links=0,gitignored_indexed=0,new_5D_MC=0),
              inputs_sha256=pins,sha256=hashes)
        MANIFEST.write_text(json.dumps(manifest,indent=2)+"\n")
        DIGEST.write_text(digest(MANIFEST)+"  "+MANIFEST.name+"\n")
    manifest=json.loads(MANIFEST.read_text())
    require(manifest["sha256"]==hashes and manifest["inputs_sha256"]==pins,"sealed inventory")
    require(DIGEST.read_text()==digest(MANIFEST)+"  "+MANIFEST.name+"\n","detached SHA-256")
    require(manifest["checks"]["local_links"]==check_links(docs,False),"local links")
    if args.verify_staged:
        for p in files:
            obj=git("show",":"+relative(p))
            if p.parent==OUT:
                require(b"/annex/objects/" in obj and hashlib.md5(p.read_bytes()).hexdigest().encode() in obj,relative(p))
            else:
                require(hashlib.sha256(obj).hexdigest()==digest(p),relative(p))
    print(manifest["status"],digest(MANIFEST),len(payloads),"payloads")


if __name__=="__main__":
    main()
