#!/usr/bin/env python3
"""Mechanical sealing of preserved, incomplete Stage A1 results at a stop.

Read saved measurements and guard receipts, write reports and SHA-256 records.
No CAS, numerical physics, reruns, clearance, or gate decision occurs here.
"""
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import subprocess

ROOT=Path(__file__).resolve().parents[3]
PREFIX='path_a_stage1_a1'
DATA=ROOT/'research/pde_ledger_v3/_measurements'/f'{PREFIX}_data'
SCRATCH=ROOT/'_scratch'/PREFIX
REPORTS=ROOT/'software/stage1_solver/reports'
TOOLS=ROOT/'software/stage1_solver/tools'


def read(path):return json.loads(path.read_text())
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def artifact(path):return {'path':str(path.relative_to(ROOT)),'bytes':path.stat().st_size,'sha256':sha(path)}


def main():
    pins=read(SCRATCH/'prelaunch_pins.json')
    baseline=subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip()
    observations={'baseline_operand':baseline,'pinned_baseline':pins['baseline_HEAD'],
                  'pinned_source_current_hashes':{p:sha(ROOT/p) for p in pins['input_sha256']}}
    (SCRATCH/'final_integrity_operands.json').write_text(json.dumps(observations,indent=2)+'\n')
    if baseline!=pins['baseline_HEAD'] or observations['pinned_source_current_hashes']!=pins['input_sha256']:
        raise RuntimeError('Immutable baseline/input mismatch; operands retained')
    runs=[]
    for folder in sorted((ROOT/'_scratch/s11c').glob(PREFIX+'_*')):
        if not folder.is_dir():continue
        if not (folder/'invocation.json').exists():
            runs.append({'guard_directory':str(folder.relative_to(ROOT)),'status':'refused_before_scientific_child',
                         'limitsVerified':False,'sampledPeakBytes':None,'kernelHwmBytes':None,'measuredSwapBytes':None})
            continue
        invocation=read(folder/'invocation.json')
        outcome=read(folder/'outcome.json') if (folder/'outcome.json').exists() else None
        samples=[json.loads(line) for line in (folder/'resource-samples.jsonl').read_text().splitlines()] if (folder/'resource-samples.jsonl').exists() else []
        stdout=(folder/'stdout').read_text() if (folder/'stdout').exists() else ''
        stderr=(folder/'stderr').read_text() if (folder/'stderr').exists() else ''
        run={'guard_directory':str(folder.relative_to(ROOT)),'invocation':invocation,'outcome':outcome,
             'limitsVerified':None if outcome is None else outcome['limitsVerified'],
             'effective_limits':read(folder/'effective-limits.json') if (folder/'effective-limits.json').exists() else None,
             'duration_validation':read(folder/'duration-validation.json') if (folder/'duration-validation.json').exists() else None,
             'sampledPeakBytes':max((int(v['memory.current']) for v in samples),default=None),
             'kernelHwmBytes':max((int(v['memory.peak']) for v in samples),default=None),
             'measuredSwapBytes':max((int(v['memory.swap.current']) for v in samples),default=None),
             'Wolfram_double_colon_stdout_lines':[line for line in stdout.splitlines() if '::' in line],
             'Wolfram_double_colon_stderr_lines':[line for line in stderr.splitlines() if '::' in line],
             'literal_stdout_lines':stdout.splitlines(),
             'status':'running' if outcome is None else ('terminal_exit_zero' if outcome['exitCode']==0 else 'terminal_nonzero')}
        runs.append(run)
    # Preserve launcher/admission failures that happen before a guard invocation exists.
    receipts=[]
    for path in sorted(SCRATCH.rglob('*')):
        if path.is_file() and (path.name in ['prelaunch.json','completion.json','guard_command.json','stop_receipt.json'] or path.name.endswith('_invocation.json') or path.name.endswith('_completion.json')):
            receipts.append({'file':artifact(path),'record':read(path)})
    successful=[r for r in runs if r['status']=='terminal_exit_zero']
    nonzero=[r for r in runs if r['status']=='terminal_nonzero']
    refused=[r for r in runs if r['status']=='refused_before_scientific_child']
    running=[r for r in runs if r['status']=='running']
    raw_seal={'runs':runs,'launcher_receipts':receipts,'visual_inspection':read(SCRATCH/'figure_visual_inspection.json')}
    (SCRATCH/'incomplete_seal_operands.json').write_text(json.dumps(raw_seal,indent=2)+'\n')
    if running:raise RuntimeError('A started guard remains nonterminal; refusing final snapshot')
    peak=max(r['kernelHwmBytes'] or 0 for r in runs);sampled=max(r['sampledPeakBytes'] or 0 for r in runs)
    bv=read(DATA/'bv_sympy.json');flat=read(DATA/'flat_polarization_sympy.json')
    ward_nonzero={spin:[(i,j,x) for i,row in enumerate(flat[spin+'_linear_Ward']['contraction']) for j,x in enumerate(row) if x!='0'] for spin in ['scalar','Dirac','Maxwell']}
    route_nonzero={spin:[(i,j,x) for i,row in enumerate(flat['Route_A_Route_B_all_momentum_comparison'][spin]['difference']) for j,x in enumerate(row) if x!='0'] for spin in ['scalar','Dirac','Maxwell']}
    p1=read(DATA/'portal_p1_m0.json')['PV_20_40_dps60'];p2=read(DATA/'portal_p2_m0.json')['PV_20_40_dps60']
    run_summary=f"{len(runs)} guarded attempts: {len(successful)} exit 0, {len(nonzero)} terminal nonzero, {len(refused)} pre-child admission refusals, {len(running)} active. Maximum sampled memory {sampled} bytes; maximum kernel HWM {peak} bytes; all recorded swap samples 0 bytes. Caps 2 GiB (4 GiB for the direct polarization tensor); no wall/CPU/inactivity deadline was imposed."
    summary=f'''# Path A Stage A1 — incomplete, stopped at verification defects

Baseline **`{baseline}`**, branch `ledger-v3-rebuild`; no new commits.

Completed in SymPy: full quadratic-curvature nonlocal spin-2/spin-0 heat form factors for scalar (general xi), Dirac and Maxwell+ghosts; a separate direct Fourier bubble/contact/tadpole calculation retaining all 10 metric components; three exact zero differences against saved E2 local multiplet coefficients. The three 10×10 Route A/Route B comparison matrices and all longitudinal Ward contractions have only zero entries. This is a SymPy result, **not completed independent Wolfram verification**.

The prescribed localized R3 operators were evaluated at epsilon `0.1, 0.01, 0.001` on three FEM meshes and two independent Dirichlet FD meshes. The exponential cutoff gives N=`7,11,16`; it is insufficient for the smooth window. At epsilon=0.1 the N/2N/4N EH moments are `2.177595092774139928...`, `2.256261300042179197...`, `2.301667076255517473...`; the 8192-interval resolvent estimate is `2.352019534716233104...`, with mesh error still to be bounded. The sharp-window mode sums converge much faster.

All 8 portal/mass preparations completed both regulator scans at 40 and 60 decimal working precision (64 parameter cases). Direct photon vertex/seagull Ward residuals and the analytic alpha=0 controls are zero. Provisional massless-bulk PV(20,40) one-loop boundaries are `|g_bulk| < {p1['g_bound_one_loop']}` (P1), and `< {p2['g_bound_one_loop']}` (P2). These await independent verification. P2 proper-time results retain the supplied **positive heat-integral sign**, which is opposite `+Tr log P`. The user resolved the earlier mass-unit ambiguity by defining `M_bulk` as inverse length.

**Stop reason:** the initial Wolfram run stalled at its 32-task cap and was stopped with explicit user approval. The fresh 64-task input audit and queued BV verification both exited `2`, each recording `Set::wrsym: Symbol $MessageList is Protected.` The scripts attempted to assign `$MessageList`; their sources and outputs are preserved. No warning was suppressed, no instrument was patched, and no completed scientific run was replayed. New calculations stopped under AGENTS.md's second-method-failure rule.

{run_summary}

Read [methods](path_a_stage1_a1_methods.md), [manifest](../../../research/pde_ledger_v3/_measurements/path_a_stage1_a1.json), and [inspected figure](figures/path_a_stage1_a1.png). Remaining: clean Wolfram verification; updated-parent full dimensional audit; complete regulated kernels/population sweeps; complex-sheet pole census; spectral densities/dispersion; static potentials; retarded impulse response and stability; independently verified portal thresholds. No review, clearance, gate verdict, commit or push was produced.
'''
    methods=f'''# Stage A1 methods, provenance, and incomplete coverage

## Immutable inputs and authorization

The baseline is `{baseline}`. Full commit/tree pins for Papers 1–5, Stages 1A–1E and B1–B3 are embedded in the manifest. The three forbidden preregistration files were not opened, searched internally, read or diffed. No external scientific document was consulted. Runtime libraries, the explicitly required guard's OS/account registry accesses, and targeted systemd diagnostics are infrastructure. No locked artifact was edited or rerun; paused R4 and blind R3 research were not used. R3 in this report denotes only the authorized bilayer regulator.

The new parent specification and subsequent portal-regulator specification are recorded in `path_a_stage1_a1_parent_config.json`. They resolve the initial portal/localization gaps and define M_bulk in inverse-length units. The initial audit retains its original mass-reading residuals as historical measurements; they are not objections to the updated parent. The old `path_a_stage1_a1_seal.py` was prepared before these clarifications and was not executed. The present sealing script supersedes its proposed incomplete report without modifying it.

## Route A: covariant heat form factors

`path_a_stage1_a1_bv.py` constructs the universal quadratic invariant coefficients using Gaussian Duhamel insertions: a transverse traceless metric insertion, conformal metric insertion, mixed scalar-endomorphism insertion and transverse bundle-connection insertion. The scalar master function is `f(u)=exp(-u/4)*sqrt(pi/u)*erfi(sqrt(u)/2)` and obeys `2u f'+(1+u/2)f=1`. The small-u coefficients come from the exact alpha-integral moments. The large-positive-u expansion is solved recursively from that equation; it is not claimed uniform across complex Stokes sectors.

The signed bundle traces are the supplied premises. The scalar endomorphism is xi R; the squared Dirac trace uses dimension 4, E=R/4 and its spin connection; Maxwell uses the vector operator minus two scalar ghosts. Conversion to Weyl and scalar curvature uses the quadratic Gauss–Bonnet identity, valid for the flat metric two-point function at arbitrary momentum. The resulting local values are:

| Field | A1 | b_W | b_R |
|---|---:|---:|---:|
| Scalar | 1/6-xi | 1/120 | xi^2/2-xi/6+1/72 |
| Dirac | 1/3 | 1/20 | 0 |
| Maxwell + ghosts | -2/3 | 1/10 | 0 |

The saved E2 measurement is read only after construction. All three saved multiplet differences are zero. The exact full nonlocal expressions and asymptotic operands are in `bv_sympy.json`; no local derivative truncation is substituted for the full f(u).

## Route B: direct metric two-point tensor

`path_a_stage1_a1_flat_polarization.py` independently constructs all ten symmetric metric Fourier vertices, their pair contacts, spin and vector connections, and endomorphism matrices. It works with densitized operators in flat L2 measure, retaining the inverse-propagator contact terms associated with that field redefinition. The Dirac calculation uses the equivalent squared Dirac determinant with the supplied signed trace. The one-loop bubble is evaluated by Schwinger parameterization and Gaussian momentum moments; the contact and a0 volume subtraction are retained separately. Longitudinal entries are computed, not projected away.

Only after emitting the full tensors and Ward contractions does the script read Route A for comparison. The difference matrices contain 300 zero entries in total. The Ward contractions have no nonzero entries: `{ward_nonzero}`. The independent Route A comparison has no nonzero entries: `{route_nonzero}`. These statements concern the common heat integrand at arbitrary u and xi, before its mass-dependent proper-time integral. O(4) covariance extends the axial-Q construction to arbitrary Euclidean momentum. They do not constitute the requested complex-plane, spectral or time-domain computation.

## R3 spectrum and integrated smooth-window tail

The matter tower uses the user's weighted Friedrichs operator on the compact support, not the unrestricted background-theta fluctuation operator from the initial audit. FEM acts on f with weighted stiffness and consistent mass; independent FD acts on psi with Dirichlet endpoints and V=b''/b. Meshes are 256/512/1024 elements and 512/1024 FD intervals. Eighty raw eigenvalues are saved per mesh, including unmodified numerical ground-state errors. The supplied exact zero mode is separately identified when evaluating loop moments. Scalar, Proca and paired-Dirac multiplicities are recorded in the parent config; full population-dependent KK form factors remain undone.

The initial exponential truncation indices are 7, 11 and 16. Doubling and quadrupling these indices changes the smooth EH moments materially. The reason is that an exponentially small term at s*kappa^2=1 does not control the proper-time integration down to s=0. No extra UV cutoff was inserted.

For an independent sum over the whole discretized spectrum, `path_a_stage1_a1_r3_resolvent.py` uses the exact identity `I1_smooth(lambda)=integral_0^2 triangle(v)/(lambda+v) dv`. The trace resolvent is the derivative of a tridiagonal log determinant. Its finite-difference operator has diagonal `(b_(i-1)+b_(i+1))/(h^2 b_i)` and off-diagonal `-1/h^2`, preserving the supplied positive ground state algebraically while converging to the same continuum operator. A sine-ground-state calibration compares this trace to an explicit discrete eigenvalue sum, with saved difference `4.67199271324e-48` at 50 decimal precision. Grids span 512 to 8192 intervals; the finest grid uses independent 32- and 64-point quadrature.

The 8192-interval, 64-point estimates of the massless scalar smooth EH moment are `2.352019534716233104273854189636748560721730673`, `3.45702889635762350229007136668899780860132869092`, and `4.69877909131078118447213860398627384391018036445`, ordered by epsilon 0.1, 0.01, 0.001. These are discrete estimates, not exact continuum numbers: the 4096-to-8192 changes remain visible in the raw files and exceed the quadrature changes. No full nonlocal R3 loop kernel has been claimed from them.

## Portals and infrared treatment

`path_a_stage1_a1_portal_algebra.py` derives the scalar-QED single vertex and quartic-dispersion seagull from the full operator. Both polynomial Ward identities have zero residuals. At zero photon momentum the heat-trace Hessian is a momentum total derivative, retaining the contact term. The low-momentum temporal and spatial coefficients are derived by angular moments and exact frequency partial fractions.

The PV prescription is the authorized two-regulator bulk-scalar sum with masses (20,40), (40,80), (80,160), (160,320) in Lambda units. The proper-time cutoff ratios are 1,2,4,8. Both portals and all four bulk masses were evaluated at 40 and 60 decimal precision, yielding 64 parameter cases and 128 precision-specific quadratures. The raw numerical coefficients, quadrature estimates, precision differences and provisional one-loop coupling boundaries are retained. Working precision is not an interval-arithmetic error certificate, and these portal coefficients still require independent Wolfram verification, including the P1 continuation/sign convention.

At zero bulk mass, separate frequency-first wavefunction integrals are conditionally infrared convergent. The speed difference is defined by a common Lorentz-covariant IR limit. Subtracting the alpha=0 integrand before radial integration adds a symmetry-proven zero under the specified regulator and makes the difference integrable; it is not an adjustable UV kinetic counterterm. The covariant PV cancellation and proper-time Gaussian angular cancellation are derived and emitted independently. The photon speed shift is `(delta Z_B-delta Z_E)/2` at one loop.

The supplied P2 proper-time functional is `+hbar*c integral ds/s Tr exp(-sP)`. This is opposite the heat-integral representation of `+hbar*c Tr log P`. The numerical PT outputs implement the literal supplied sign and are labeled accordingly; the PV outputs use +Tr log. A physical bosonic-determinant PT reading reverses the signed one-loop coefficient. The absolute-value coupling boundary is unchanged by that sign reversal at this order. No sign was silently patched to create regulator agreement. Coupling boundaries that exceed the perturbative regime are not assertions of higher-order control.

## Wolfram stop and execution record

The initial Wolfram audit remained at TasksCurrent=TasksMax=32, with about 45 seconds CPU after an hour. Targeted systemd state and process-tree observations are retained. The user explicitly authorized stopping only that service and a fresh 64-task attempt. A serial-kernel lock prevented overlap with the queued BV verifier. The exact original science source was reused, all original artifacts retained, and the fresh output placed in a separate directory. The original guarded attempt exited 1 after the approved stop, with no child completion receipt.

The fresh input audit and the queued BV verifier both completed algebra but exited 2. Each emitted `Set::wrsym: Symbol $MessageList is Protected.` because the scripts assigned `$MessageList={{}}`. These are instrumentation defects authored in this task. The zero-message requirement is not satisfied; mathematical output is preserved but no clean Wolfram verification is claimed. No suppression, allowlist, patch, automatic retry or review followed. The repository's second-method-failure stop condition was applied. A proposed two-line deletion is saved under scratch for user consideration; it has not been applied.

{run_summary}

Every scientific job used the unchanged pooled guard. Guard invocation, effective limits, duration receipts, sampled peaks, kernel HWM, swap samples, exits and literal stdout are embedded or hashed in the manifest. CPU deadlines were not introduced; the original guard does not separately serialize inherited RLIMIT_CPU. The two pre-child refusals are preserved: a sandbox read-only admission lock, then a full worker budget. Neither started a scientific child. The later host-access and capacity-available invocations were distinct and did not replay completed calculations. Plotting used saved measurements only and was guarded; the figure was visually inspected.

## Unfinished work and next authorized step

Stage A1 is not complete. Outstanding work includes clean independent Wolfram checks, the updated-parent full dimension audit, full regulator/population kernels, both-sheet complex-q^2 and complex-omega census with justified completeness claims, spectral densities and sum rules, static potentials, causal real-time inversion with an independent check, and independently verified portal thresholds. No Euclidean or complex-pole absence, decay law, static Yukawa prescription, or classical stability result is inferred from these partial calculations.

The immediate proposed next step is explicit user authorization to correct the protected-symbol assignments and perform fresh, separately pinned verification runs. Existing completed calculations and all failed/stopped evidence must remain intact. No commit, push, review, clearance or gate decision is part of this record.
'''
    for name,body in [(PREFIX+'.md',summary),(PREFIX+'_methods.md',methods)]:
        with (REPORTS/name).open('x') as stream:stream.write(body)
    generated=set(TOOLS.glob(PREFIX+'_*'));generated.update(DATA.rglob('*'));generated.update(SCRATCH.rglob('*'))
    generated.update([REPORTS/(PREFIX+'.md'),REPORTS/(PREFIX+'_methods.md'),REPORTS/'figures'/(PREFIX+'.png')])
    for folder in (ROOT/'_scratch/s11c').glob(PREFIX+'_*'):generated.update(folder.rglob('*'))
    artifacts=[artifact(p) for p in sorted(generated) if p.is_file()]
    manifest={'schema':'path_a_stage1_a1.incomplete-preserved-results.v1','sealed_utc':datetime.now(timezone.utc).isoformat(),
        'stage_complete':False,'status':'stopped_at_two_Wolfram_verification_defects',
        'baseline_HEAD':baseline,'initial_prelaunch_pins':pins,'authorized_parent':read(TOOLS/(PREFIX+'_parent_config.json')),
        'run_summary':run_summary,'guarded_run_records':runs,'launcher_and_prelaunch_records':receipts,
        'source_integrity_observations':observations,'SymPy_Ward_nonzero_entries':ward_nonzero,
        'SymPy_Route_A_B_nonzero_entries':route_nonzero,'artifacts':artifacts,
        'visual_inspection':raw_seal['visual_inspection'],
        'uncomputed':['clean independent Wolfram verification','updated-parent full dimensional audit','full regulator/population kernel sweeps','complex first/second-sheet pole census','spectral densities and dispersion closure','static potentials','retarded impulse response and independent stability check','independent portal threshold verification'],
        'hash_scope':'All listed generated files are hashed. This manifest is sealed by a separate .json.sha256 sidecar; neither can recursively include its own hash.'}
    path=ROOT/'research/pde_ledger_v3/_measurements'/(PREFIX+'.json')
    with path.open('x') as stream:json.dump(manifest,stream,indent=2);stream.write('\n')
    with path.with_suffix('.json.sha256').open('x') as stream:stream.write(sha(path)+'  '+path.name+'\n')
    print(json.dumps({'manifest':str(path),'artifact_count':len(artifacts),'stage_complete':False,'run_summary':run_summary}),flush=True)


if __name__=='__main__':main()
