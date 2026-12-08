"""Collect Phase 1 outcomes after the single smoke guard and scratch-only analysis exit."""
import ast
import csv
import json
import math
import os
from pathlib import Path
import subprocess
from m1c_ext_worker import ROOT,HERE,CONTROLS,implementation,read_json,require,sha,validate,valid_file

OUT=ROOT/CONTROLS
SCRATCH=ROOT/"_scratch/m1c_ext_smoke"
GUARDS=ROOT/"_scratch/s11c/model-m-stage1c-ext"
LOCK="d550d3236d1befef690f2ca882091246cc8ac8d0"
PARENT="3c59c7549a9b7ae6ad817fd662eb2d8335938857"
SCRIPTS=["controls.py","sympy.py","wolfram.wl","design_check.py","flat.py","solve.cpp","worker.py",
         "cloud_runner.py","postprocess.py","phase1.py"]
def relative(p):return str(p.relative_to(ROOT))
def git(*args):
    return subprocess.check_output(["git",*args],cwd=ROOT,text=True).strip()
def guard(folder,complete=True):
    spec=read_json(folder/"invocation.json");limits=read_json(folder/"limit-validation.json")
    duration=read_json(folder/"duration-validation.json")
    require(spec["pool"]=="model-m-stage1c-ext" and spec["memoryMax"]==4*(1<<30) and spec["swapMax"]==0,"guard admission")
    require(limits["verified"] and int(limits["actual"]["memory.swap.max"])==0 and int(limits["actual"]["memory.max"])==4*(1<<30),"enforced limits")
    require(duration["verified"] and duration["actual"]["RuntimeMaxUSec"]=="infinity" and duration["actual"]["Restart"]=="no","duration")
    require(all(spec[k] is None and duration[k] is None for k in ("wallDeadlineSeconds","inactivityDeadlineSeconds")),"deadlines")
    samples=[json.loads(s) for s in (folder/"resource-samples.jsonl").read_text().splitlines()]
    require(samples and all(int(row["memory.swap.current"])==0 for row in samples),"swap samples")
    if not complete:return dict(running_at_record=True,receipt=relative(folder))
    outcome=read_json(folder/"outcome.json");require(outcome["limitsVerified"] and (outcome["exitCode"]!=0 if folder.name=="smoke" else outcome["exitCode"]==0),"unexpected guard result: "+folder.name)
    return dict(exit_code=outcome["exitCode"],wall_sec=outcome["wallSeconds"],child_sec=(outcome["childOutcome"] or {}).get("wallSeconds"),
                peak_bytes=max(int(row["memory.peak"]) for row in samples),samples=len(samples),receipt=relative(folder),
                receipt_sha256={p.name:sha(p) for p in sorted(folder.iterdir()) if p.is_file()})
def main():
    require(git("branch","--show-current")=="master" and git("log","-1","--format=%H %P %G?")==LOCK+" "+PARENT+" G","signed blind lock")
    require(not git("ls-files","-m","--","research/pde_ledger_v3/_measurements/model_m_stage1c.json",
                    "research/pde_ledger_v3/_measurements/model_m_stage1c_data"),"prior tracked data changed")
    files=[HERE/("m1c_ext_"+name) for name in SCRIPTS]
    for path in files:
        if path.suffix==".py":
            require(not any(isinstance(n,ast.Assert) for n in ast.walk(ast.parse(path.read_bytes(),filename=str(path)))),"Python assert")
    require(all(token not in (HERE/"m1c_ext_wolfram.wl").read_text() for token in ("Off[","Quiet[","Check[")),"Wolfram message suppression")
    names=sorted(p.parent.name for p in GUARDS.glob("*/invocation.json"))
    expected={"meanfield","sympy","wolfram","design","build","flat","smoke","cloud-preflight","post-preview","phase1","build-v2","flat-v2","smoke-v2"}
    require(set(names)==expected,"unexpected guarded workload list")
    receipts={name:guard(GUARDS/name,name!="phase1") for name in names}
    require(read_json(GUARDS/"wolfram/invocation.json")["tasksMax"]==64,"Wolfram tasks")
    require(all("::" not in (GUARDS/"wolfram"/f).read_text() for f in ("stdout","stderr")) and
            read_json(OUT/"wolfram.json")["kernelMessages"]==[],"kernel messages")
    rows=read_json(OUT/"shards.json");r=rows[4];path=SCRATCH/"shard_smoke.json"
    require(r["H"]==4 and r["beta_in"]==1.27 and r["replica"]==0 and r["m_in"]==-1.1 and r["side"]=="left","smoke ID")
    result=read_json(path);validate(result,r,implementation())
    require(valid_file(path,r,implementation()),"resumption check")
    events=[json.loads(l) for l in (SCRATCH/"evaluations-v2.jsonl").read_text().splitlines()]
    steps=result["minimum"]["steps"]
    evals=[e for s in steps for e in s["evaluations"] if not e["reused_start"]]
    require(len(events)==2+len(evals)+8,"physical solve count")
    require(events[0]["sigma"]==[m["sigma"] for m in result["leaf"]["modes"]],"event integrity")
    elapsed=result["wall_time"];end=result["minimum"]["solve"]
    summary=dict(shard_id=4,separate_shards_executed=1,wall_time=elapsed,guard_wall_sec=receipts["smoke-v2"]["wall_sec"],
        peak_bytes=receipts["smoke-v2"]["peak_bytes"],non_reused_line_solves=len(evals),dispersion_solves=8,
        total_operator_solves=len(events),theta_leaf=r["theta_leaf"],theta_min=end["theta"],
        sigma_leaf=[m["sigma"] for m in result["leaf"]["modes"]],sigma_min=[m["sigma"] for m in end["modes"]],
        velocities=[p["velocity"] for p in result["dispersion"]],asymmetries=[p["asymmetry"] for p in result["dispersion"]],
        maximum_plaquette_drift=max(e["plaquette_drift"] for e in events),maximum_adjoint_error=max(e["adjoint_error"] for e in events),
        maximum_absolute_left_residual=max(v for e in events for v in e["left_residual"]),
        maximum_relative_left_residual=max(v for e in events for v in e["rel_residual"]),
        maximum_terminal_bracket_rad=max(s["bracket"][1]-s["bracket"][0] for s in steps),
        H_matvecs=sum(e["n_matvecs"] for e in events),result_sha256=sha(path))
    tiers={}
    for label,tol in (("full",2.95e-6),("brent",1e-4)):
        subset=[e for e in events if e["tol"]==tol]
        require(len(subset)==(10 if label=="full" else len(evals)),"tolerance routing")
        modes=[(s,l,r,n,e["normal_floor"]) for e in subset for s,l,r,n in zip(e["sigma"],e["left_residual"],e["rel_residual"],e["normal_residual"])]
        require(all(l<=tol*max(s,1e-4) or n<=f for s,l,r,n,f in modes),"residual floor")
        tiers[label]=dict(solves=len(subset),modes=len(modes),tol=tol,normal_floor=modes[0][-1],
            maximum_absolute=max(x[1] for x in modes),maximum_relative=max(x[2] for x in modes),
            maximum_normal=max(x[3] for x in modes),accepted_only_by_normal_floor=sum(l>tol*max(s,1e-4) for s,l,r,n,f in modes))
    summary["residual_tiers"]=tiers
    preserved={}
    for line in (SCRATCH/"v1/preserved.sha256").read_text().splitlines():
        digest,name=line.split(maxsplit=1)
        require(sha(ROOT/name)==digest,"completed v1 control changed: "+name)
        preserved[name]=digest
    flat=read_json(OUT/"flat_unit_v2.json");design=read_json(OUT/"design_checks.json")
    require(flat["finite_slab_pass"] and not flat["requested_sine_pass"],"flat control disposition")
    # Upload manifest covers originals needed on a plain VM, using the content of annexed files.
    meas=OUT.parent;old=meas/"model_m_stage1c_data";parent=meas/"model_m_stage1c.json"
    deploy={HERE/f"m1c_ext_{s}" for s in ("solve.cpp","worker.py","cloud_runner.py","postprocess.py")}
    deploy.update({OUT/"shards.json",OUT/"meanfield.json",parent,old/"wall_metrics.csv"})
    for row in rows:deploy.add(ROOT/row["links_relpath"])
    (OUT/"cloud_inputs.sha256").write_text("".join(f"{sha(p)}  {relative(p)}\n" for p in sorted(deploy)))
    data_files=[OUT/n for n in ("shards.json","sources.json","meanfield.json","sympy.json","wolfram.json","flat_unit.json",
                                "design_checks.json","flat_unit_v2.json","cloud_inputs.sha256")]
    measurements=dict(schema="m1c-ext-phase1",lock=LOCK,parent=PARENT,branch="master",signature="G",
        disposition="finite-slab SVD passes; requested H=4 pure-sine gate fails",input_manifest_sha256=sha(parent),
        controls=dict(snapshots=16,mass_cases=80,shards=160,minimization=96,dispersion=32,python_asserts=0,wolfram_jobs=1,
            wolfram_messages=0,flat_svd_error=flat["maximum_svd_error"],flat_pure_sine_error=flat["requested_sine_error"],
            cas_max_difference=flat["cross_engine_maximum"],finite_free_slabs=design["finite_free_controls"]),
        smoke=summary,preserved_outputs=preserved,interrupted_unit="smoke",guard_records=receipts,cloud_required_files=len(deploy),
        sha256={relative(p):sha(p) for p in files+data_files+[path]},
        created_for_review=[relative(p) for p in files+data_files+[OUT/"phase1.json",OUT/"phase1.md"]],
        scratch_only=sorted(relative(p) for p in SCRATCH.rglob("*") if p.is_file() and not p.is_relative_to(SCRATCH/"tmp")),
        cloud_command="python3 -B software/stage1_solver/scripts/m1c_ext_cloud_runner.py --workers 80 --out-dir research/pde_ledger_v3/_measurements/model_m_stage1c_ext_data/shard_results")
    (OUT/"phase1.json").write_text(json.dumps(measurements,allow_nan=False,indent=1)+"\n")
    lines=["# Model M · M1c-ext Phase 1","",f"Signed lock on master: `{LOCK}`. Phase 1 stopped after shard 004. The literal free-sine gate failed. The independent finite-volume SVD and full 5D solver agree.",
           "","## Deterministic controls","",
           "[4+1D SUBSTRATE INPUT] The sixteen verified zero-persistent-flux wall fields use the original Wilson hopping and adjoint, periodic spinors, and the prescribed smooth mass. The interacting exterior bare mass is +0.3. The +1.87 exterior is a separate flat-link control. Both signs of the parallel probe use 0.05 rad/link.",
           "","[DERIVED] The two-spin reduction of D at fixed parallel momentum has diagonal blocks C and C† and off-diagonal i s, with s² = Σ sin²p in the flat control. C has Wilson diagonal 1+m(w)+Σ(1−cos p) and one periodic normal hop. The squared spectrum is s² plus the eigenvalues of C†C, with the spin and chiral multiplicities retained. A finite transverse singular value shifts the first parallel branch; a higher p=0 transverse mode can also precede it. The last column is the zero-energy decay factor across the positive-mass arc, Π[1+m(w)]⁻¹.",
           "","| H/a | m_out | σ₀…₃ | σ₄,₅ | p class of σ₄ (units 2π/8) | exterior transfer |","|---|---|---|---|---|---|"]
    for f in design["finite_free_controls"]:
        lines.append(f"| {f['H']} | {f['m_out']} | {f['sigma'][0]:.9g} | {f['sigma'][4]:.10f} | {tuple(f['class_of_fifth'])} | {f['exterior_zero_energy_transfer']:.3g} |")
    lines+=["",f"[DERIVED] On the requested H/a=4, +1.87 control, the maximum six-level solver/SVD discrepancy is {flat['maximum_svd_error']:.3g}. The fifth singular value differs from 1/√2 by {flat['requested_sine_error']:.9g}. Raising the exterior mass suppresses the periodic return path. The independent CAS spectra agree to {flat['cross_engine_maximum']:.2g}; all ten oriented plaquettes and the algebraic Weyl velocity identity passed, with zero Wolfram messages.",
        "","[DERIVED] The mean-field table includes the first six levels of the full momentum grid (70 classes with orbit and spin multiplicity), the six at p=0, and the corresponding layer densities. The twist uses the normalized projector trace of the lowest p=0 multiplet. It weights the complex loops before taking the phase, excludes w=0 and the periodic midpoint, and uses no interacting eigenvector.",
        "","## Single local smoke shard","",f"[DERIVED] H/a=4, βᵢₙ=1.27, replica 0, mᵢₙ=−1.1, left leaflet. Seconds from the monotonic clock are {elapsed['leaf_sec']!r} for the initial six, {elapsed['minimization_sec']!r} for the two coordinate sweeps including the final six, and {elapsed['dispersion_sec']!r} for the eight probes. Worker total {elapsed['total_sec']!r} s. Guard wall time {summary['guard_wall_sec']!r} s. Peak cgroup memory {summary['peak_bytes']} bytes, zero swap.",
        "","| k | σ at leaflet twist | σ at minimizing twist | populated v wall (leaf / minimum) |","|---|---|---|---|"]
    for i,(a,b) in enumerate(zip(result["leaf"]["modes"],end["modes"])):
        lines.append(f"| {i} | {a['sigma']:.9g} | {b['sigma']:.9g} | {a['v']['dominant_wall']} / {b['v']['dominant_wall']} |")
    lines+=["","| Direction | σ(−0.05) | σ(+0.05) | velocity | asymmetry |","|---|---|---|---|---|"]
    for p in result["dispersion"]:
        lines.append(f"| {'txyz'[p['mu']]} | {p['minus']['sigma'][0]:.8g} | {p['plus']['sigma'][0]:.8g} | {p['velocity']:.7g} | {p['asymmetry']:.3g} |")
    lines+=["",f"[DERIVED] Over all {len(events)} solver queries, maximum plaquette drift {summary['maximum_plaquette_drift']:.3g}, adjoint discrepancy {summary['maximum_adjoint_error']:.3g}, absolute left residual {summary['maximum_absolute_left_residual']:.3g}, relative left residual {summary['maximum_relative_left_residual']:.3g}. Largest terminal coordinate bracket {summary['maximum_terminal_bracket_rad']:.6g} rad/link. The cgroup peak and absolute timings include the actual worker process on this host.",
        "","[DERIVED] The block Krylov basis uses a degree-eight Chebyshev polynomial of D†D with thick restarts and complex Hermitian Rayleigh–Ritz projection on D†D. Convergence accepts a direct left residual ≤ tol × max(σ,10⁻⁴) or the normal residual σ × err below its tier floor (≤10⁻¹² full, ≤10⁻¹¹ Brent). Full queries use tol = 2.95 × 10⁻⁶ and intermediate Brent queries use 10⁻⁴. Timings and matvec counts on a mode refer to the shared solve. A matvec counts one normal-operator product; separate adjoint and direct residual checks are outside that count. Warm starts retain the low Ritz subspace and add independent directions. The two deterministic bounded Brent sweeps minimize the lowest branch along the scheduled coordinates. Finite tolerance and two sweeps do not certify the global torus minimum. A face is populated at weight ≥0.05; an exclusive populated face gets its side label, and the other cases get the operational label delocalized. All weights are retained.",
        "","## Orchestrator handoff","",
        "Copy the 24 regular-file contents listed in cloud_inputs.sha256 and the checksum file itself, retaining repository-relative paths. Materialize the 16 annexed inputs on the VM. The runtime requires Python 3.10+ and a C++17 compiler. Python dependencies for the local deterministic controls are NumPy and SymPy plus a Wolfram kernel; optional report rendering uses Matplotlib.",
        "","From the repository root, verification on the VM is:",
        "```sh","sha256sum -c research/pde_ledger_v3/_measurements/model_m_stage1c_ext_data/cloud_inputs.sha256",
        "python3 -B software/stage1_solver/scripts/m1c_ext_cloud_runner.py --workers 80 --out-dir research/pde_ledger_v3/_measurements/model_m_stage1c_ext_data/shard_results --verify-only","```",
        "","After orchestrator review, the remote execution and Phase 2 report commands are:",
        "```sh",measurements["cloud_command"],
        "python3 -B software/stage1_solver/scripts/m1c_ext_postprocess.py --shards research/pde_ledger_v3/_measurements/model_m_stage1c_ext_data/shard_results","```",
        "","The driver verifies all sixteen link hashes, compiles for the host, and allocates one serial solver to each worker. Finished shards carry a row binding, source hashes, internal SHA-256 and numerical diagnostics. On a restart only valid outputs are skipped. The final checksum list covers all 160 files. Use --tables-only on a host without Matplotlib. The Phase 2 figure defaults to software/stage1_solver/reports/figures/model_m_stage1c_ext.png.",
        "","[Numerical record and exact file inventory](phase1.json) · [Shard manifest](shards.json) · [Remote transfer checksums](cloud_inputs.sha256)"]
    lines+=["","## Revision and numerical precision","",
        "The original smoke unit was stopped at the operator precision floor by user instruction. Its partial trace and guard receipt remain in scratch. Seven previously completed deterministic payloads were verified byte-identical after the revision. Only the new binary's flat check and one corrected interacting shard were run. The finite-volume pure-sine prediction remains an open gate for orchestrator review.",
        "","| Query class | Solves | Levels | Max absolute left residual | Max relative left residual | Max normal residual | Floor-only acceptances |",
        "|---|---|---|---|---|---|---|"]
    for label,t in tiers.items():
        lines.append(f"| {label} | {t['solves']} | {t['modes']} | {t['maximum_absolute']:.4g} | {t['maximum_relative']:.4g} | {t['maximum_normal']:.4g} | {t['accepted_only_by_normal_floor']} |")
    (OUT/"phase1.md").write_text("\n".join(lines)+"\n")
    print(json.dumps(summary,indent=1))
if __name__=="__main__":main()
