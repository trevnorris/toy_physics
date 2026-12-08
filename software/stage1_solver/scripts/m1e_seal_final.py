"""Content-addressed final Stage M1e seal and Git/annex index verification."""
import argparse
import ast
from datetime import datetime
import hashlib
import json
from pathlib import Path
import re
import subprocess

from m1e_response import ROOT,OUT
from m1e_seal import MEAS,SCRIPTS,REPORT,MANIFEST,DIGEST,digest,git,relative,require,check_links
from m1e_summary import HISTORY

LOCK="7f3dd824cf36cba3e8c1cf8c69885ecbfd633967"
INITIAL="41b13ebd8b7a2676e29139ba3e843d089f6ecd7d"
PARENT="08275e7d5766029cbaa22eae2a8fededbb4d8d20"
ROUND1="eae4dcae23ad3dcd706d4e6870fdc10f539c672cc085d2568beb7007e8724f14"
ROUND2="5dbd866044887c2c84c323789e57fd11a79a68007f758955841655126f85ea4a"
STAGES={"stage1d":"832129f436bdde502fa06a438d3619557e2f786e8737b10b1893267d993afeb4",
        "stage1c_ext":"a5d4b7ff3d4e24872f7ccf590fdcbbdfcc0c7257b9d1682c42fe8615682625c2",
        "stage1c":"53076de1efbbb1049286c567bab8c8193c3617e86765eae401a91cdeaa0c7843",
        "stage1b_pilot":"9ab91ebfaeec7cf8b8fff8f0bcf43848da7db959528965eaa3371273ba30c81c"}
OLD={"continuum_response.csv":"e7a6077d7363c70f3f2c6cb380dc1e0c97566b6dea5683bb30bbe9085bd544b6",
     "gauge_normalization.csv":"0b94d918588f1313dd83067f018ed241f62da41b2e34813bea5682f280e8f719",
     "response_sympy.json":"5f719a2c9d407202724f22dac54032dd6776ad48424539bf008768621c54b2e3",
     "response_wolfram.json":"b289ae2378911402be5a810e3e81bb8d8d74389b4455c7cf6ad3709cda92c278",
     "translation_check.csv":"9ef6930d44fee2fe177a83a0aa128c67bb2fed9e613099311fb8739a7f330153",
     "wall_sympy.json":"2bf7acdb949e6520d4f413bcfe579dc945ecb1fae34c7e69ee648a5f39a5adc1"}
RUN=ROOT/"_scratch/s11c/model_m_stage1e"


def input_hashes():
    pins={}
    archives={}
    for stage,d in STAGES.items():
        p=MEAS/("model_m_"+stage+".json")
        require(digest(p)==d,stage)
        pins[relative(p)]=d
        archives[stage]=json.loads(p.read_text())["sha256"]
    bare=[ROOT/"scripts/s11c_guarded_run.py",
          *(SCRIPTS/f for f in ("m1c_ext_controls.py","m1c_common.py","m1d_lattice.py","m1d_wall.py")),
          *(ROOT/"research/papers/path_a_induced_gravity_stability"/f for f in ("manuscript.tex","numbers.tex"))]
    for p in bare:
        d=digest(p)
        require(hashlib.sha256(git("show",LOCK+":"+relative(p))).hexdigest()==d,relative(p))
        pins[relative(p)]=d
    snap=json.loads((OUT/"quenched_inputs.json").read_text())
    require(len(snap)==48 and sum(p.endswith("/links-64.bin") for p in snap)==16,"snapshot inputs")
    sources={p:"stage1c" for p in snap}
    for name in ("scalar_bessel.csv","wilson_pressure.csv","continuation/exterior_string.csv"):
        sources[relative(MEAS/"model_m_stage1b_pilot_data"/name)]="stage1b_pilot"
    sources[relative(MEAS/"model_m_stage1d_data/wall.csv")]="stage1d"
    for name,stage in sources.items():
        d=digest(ROOT/name)
        require(d==archives[stage][name] and (name not in snap or snap[name]==d),name)
        pins[name]=d
    return dict(sorted(pins.items()))


def verify_guards():
    science={"continuum","wall_check","gauge_normalization","wolfram","stop_reports",
             "amended_fourier","amended_snapshots","amended_thin","amended_sympy","amended_wolfram",
             "amended_combine","amended_vacuum","amended_vertices","amended_comparisons_import",
             "amended_levels","amended_tuning","amended_vertex_sympy","amended_vertex_wolfram",
             "amended_profiles","amended_summary","amended_figure","amended_factor_sympy",
             "amended_factor_wolfram_series","amended_census_totals","amended_slope_cauchy","amended_full_reports",
             "round2_figure","round2_reports","round3_figure","round3_reports"}
    science.update(p.name for p in RUN.glob("BZ_*"))
    science.update(p.name for p in RUN.glob("sector_W-*") if (p/"outcome.json").is_file())
    require(len([n for n in science if n.startswith("sector_W-")])==9,"sector coverage")
    require(len([n for n in science if n.startswith("BZ_")])==8,"BZ coverage")
    unsuccessful={"amended_factor_wolfram","amended_comparisons","amended_slope_check"}
    intervals=[]
    for name in science|unsuccessful:
        folder=RUN/name
        load=lambda s:json.loads((folder/(s+".json")).read_text())
        inv=load("invocation")
        end=load("outcome")
        require((end["exitCode"]!=0)==(name in unsuccessful),name)
        require(load("limit-validation")["verified"] and load("duration-validation")["verified"],name)
        require(load("effective-limits")["memory.swap.max"]=="0" and inv["swapMax"]==0,name)
        require(inv["wallDeadlineSeconds"] is None and inv["inactivityDeadlineSeconds"] is None,name)
        for line in (folder/"resource-samples.jsonl").read_text().splitlines():
            require(int(json.loads(line)["memory.swap.current"])==0,name)
        if any("m1e_wolfram.wl" in s for s in inv["command"]):
            require(inv["tasksMax"]==64 and all("::" not in (folder/s).read_text() for s in ("stdout","stderr")),name)
            t=datetime.fromisoformat(inv["startedUtc"]).timestamp()
            intervals.append((t,t+end["wallSeconds"]))
    intervals.sort()
    require(all(a[1]<=b[0] for a,b in zip(intervals,intervals[1:])),"overlapping Wolfram jobs")
    require(len(intervals)==5,"Wolfram run coverage")


def check_index(files):
    for p in files:
        name=relative(p)
        obj=git("show",":"+name)
        if p.parent==OUT:
            require(b"/annex/objects/" in obj and hashlib.md5(p.read_bytes()).hexdigest().encode() in obj,name)
        else:
            require(hashlib.sha256(obj).hexdigest()==digest(p),name)


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--verify-staged",action="store_true")
    args=parser.parse_args()
    require(git("rev-parse","HEAD","HEAD^","HEAD^^").decode().splitlines()==[LOCK,INITIAL,PARENT],"lock ancestry")
    require(git("branch","--show-current").strip()==b"master","branch")
    scripts=sorted([*SCRIPTS.glob("m1e_*.py"),SCRIPTS/"m1e_wolfram.wl"])
    docs=[REPORT/"model_m_stage1e.md",REPORT/"model_m_stage1e_methods.md"]
    data=sorted(OUT.iterdir())
    for p in data:
        require(p.is_file() and p.suffix in (".csv",".json") and
            not re.search(r"receipt|guard|checkpoint|stdout|stderr|seal|journal",p.name,re.I),p.name)
        require(p.name in docs[1].read_text(),"missing data index "+p.name)
    for p in scripts:
        if p.suffix==".py":
            require(not any(isinstance(n,ast.Assert) for n in ast.walk(ast.parse(p.read_text()))),p.name)
        else:
            require(not re.search(r"\b(?:Off|Quiet|Check)\s*\[|\$MessageList\s*(?:=|:=)",p.read_text()),p.name)
    for name,expected in OLD.items():
        require(digest(OUT/name)==expected,"preservation "+name)
    for group in ("vertex","sector","continuation"):
        sy=json.loads((OUT/(group+"_sympy.json")).read_text())
        wo=json.loads((OUT/(group+"_wolfram.json")).read_text())
        require(not wo["kernelMessages"] and sy==wo["identities"] and set(sy.values())=={"0"},group)
    payload=sorted([*scripts,*data,*docs,REPORT/"figures/model_m_stage1e.png"])
    allfiles=[*payload,MANIFEST,DIGEST]
    ignored=subprocess.run(["git","check-ignore","--no-index","--",*[relative(p) for p in allfiles]],
                           cwd=ROOT,capture_output=True)
    require(ignored.returncode==1 and not ignored.stdout,"ignored deliverable")
    inputs=input_hashes()
    hashes={relative(p):digest(p) for p in payload}
    links=check_links(docs,False)
    summary=json.loads((OUT/"summary.json").read_text())
    manifest=dict(schema="model-m-stage1e/1",status="revised, Round 3 independent blind audit pending",
        lock=LOCK,initial_lock=INITIAL,parent_commit=PARENT,
        parent_manifest="research/pde_ledger_v3/_measurements/model_m_stage1d.json",parent_sha256=STAGES["stage1d"],
        partial_stop_manifest_sha256=HISTORY,preserved_payloads_sha256=OLD,
        round1_audit=dict(manifest_sha256=ROUND1,verdict="REVISE",scope="Text and figure items B1–B5",
                          addressed=["B1","B2","B3","B4","B5","N2"],
                          preserved_scientific_payloads=len(data),science_replays=0),
        round2_audit=dict(manifest_sha256=ROUND2,verdict="REVISE",scope="B2 data-index wording",
                          closed=["B1","B3","B4","B5","N2"],
                          addressed=["B2 data index","vacuum_force.csv column label","fine-interval axis label"],
                          preserved_scientific_payloads=len(data),science_replays=0),
        scope="Conditional one-loop response to a prescribed metric. Four-sector matched census: theta, z, psi, a_M. Resting rho has constant M0 and zero excess. Resting phi with kinetic step is omitted. Metric origin, universal coupling, and two-mouth Newtonian free fall remain open.",
        tasks=["M1e.1","M1e.2","M1e.3","M1e.4","M1e.5"],
        numerical_qualifications=[
            "The native three-point DSG zero is a local truncation diagnostic. Both matched amended criteria pass.",
            "Wide, sampled infinite-line DSG Fourier results retain their finite-box dependence.",
            "The plain tensor grid missed one fine-spacing theta slope tolerance. The Duffy refinement and independent Bessel integration agree.",
            "The additional real finite-difference witness missed one absolute tolerance. Independent complex-contour differentiation agrees with the analytical Wilson derivative.",
            "G_ind uses the localized-excess assumption. Lattice response admits local symmetry-breaking counterterms.",
            "N14: bare quenched snapshot stress cannot determine the q-to-zero slope or the sign of A1."],
        checks=dict(data_files=len(data),scripts=len(scripts),payloads=len(payload),local_links=links,
            broken_local_links=0,gitignored_files=0,process_receipts_indexed=0,
            preserved_payloads=len(OLD),python_AST_asserts=0,wolfram_suppressions=0,
            wolfram_kernel_messages=0,maximum_concurrent_kernels=1,observed_swap_bytes=0,
            new_5D_MC=0,continuum_cases=summary["continuum"]["cases"],
            refined_translation_cases=summary["translation"]["refined_tests"],
            matter_census_rows=summary["matter_census"]["counts"]["total"],
            archived_snapshots=summary["exploratory_quenched"]["snapshots"]),
        inputs_sha256=inputs,sha256=hashes)
    if args.verify_staged:
        require(json.loads(MANIFEST.read_text())==manifest,"final manifest content")
        check_index(allfiles)
    else:
        verify_guards()
        require(digest(MANIFEST)==ROUND2,"Round 2 audited predecessor")
        audited=json.loads(MANIFEST.read_text())
        require(audited["round1_audit"]==manifest["round1_audit"],"Round 1 audit history")
        require(audited["inputs_sha256"]==inputs and set(audited["sha256"])==set(hashes),
                "Round 2 inputs and payload inventory")
        require(len(data)==58 and all(hashes[relative(p)]==audited["sha256"][relative(p)] for p in data),
                "Round 2 scientific payload hashes")
        expected={relative(p) for p in [REPORT/"model_m_stage1e_methods.md",REPORT/"figures/model_m_stage1e.png",
                  SCRIPTS/"m1e_figure.py",SCRIPTS/"m1e_reports.py",SCRIPTS/"m1e_seal_final.py"]}
        require({p for p,h in hashes.items() if h!=audited["sha256"][p]}==expected,
                "Round 3 editorial change set")
        tmp=RUN/"amendment_history/round3_manifest.json"
        tmp.write_text(json.dumps(manifest,indent=2,ensure_ascii=False)+"\n")
        tmp.replace(MANIFEST)
        DIGEST.write_text(digest(MANIFEST)+"  "+MANIFEST.name+"\n")
    require(DIGEST.read_text()==digest(MANIFEST)+"  "+MANIFEST.name+"\n","detached digest")
    print(digest(MANIFEST),len(payload),"payloads,",len(inputs),"pinned inputs")


if __name__=="__main__":
    main()

