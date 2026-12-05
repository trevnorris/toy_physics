#!/usr/bin/env python3
"""Freeze an explicitly incomplete Stage A1 evidence snapshot at a stop.

Bookkeeping only: no scientific calculation, kernel launch, retry, or review.
Live sources are copied, never stopped or changed. Their copies, not their
subsequently changing paths, are covered by the snapshot hashes.
"""
from datetime import datetime,timezone
import hashlib,json
from pathlib import Path
import subprocess

ROOT=Path(__file__).resolve().parents[3]
P='path_a_stage1_a1'
DATA=ROOT/'research/pde_ledger_v3/_measurements'/f'{P}_data'
SCRATCH=ROOT/'_scratch'/P
REPORTS=ROOT/'software/stage1_solver/reports'
TOOLS=ROOT/'software/stage1_solver/tools'

def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def now():return datetime.now(timezone.utc).isoformat()


def main():
    started=now();pins=read(SCRATCH/'prelaunch_pins.json');baseline=subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip();branch=subprocess.check_output(['git','branch','--show-current'],cwd=ROOT,text=True).strip()
    summary=read(DATA/'resumed_stop_summary.json');snapshot=SCRATCH/'resumed_stop_snapshot';snapshot.mkdir(exist_ok=False)
    visual={'inspected_utc':now(),'figure':str((REPORTS/'figures'/f'{P}.png').relative_to(ROOT)),'sha256':sha(REPORTS/'figures'/f'{P}.png'),'visually_inspected':True,'observation':'All four panels, labels, legends and six pole markers are legible. No clipping. The title states incomplete global-census and time-domain coverage. Bands are labeled as mesh enclosures.'}
    (SCRATCH/'resumed_figure_visual_inspection.json').write_text(json.dumps(visual,indent=2)+'\n')
    sources=set(p for p in TOOLS.glob(P+'_*') if p.is_file());sources.update(p for p in DATA.rglob('*') if p.is_file())
    sources.update(p for p in SCRATCH.rglob('*') if p.is_file() and snapshot not in p.parents)
    guardfolders=sorted(p for p in (ROOT/'_scratch/s11c').glob(P+'_*') if p.is_dir())
    for f in guardfolders:sources.update(p for p in f.rglob('*') if p.is_file())
    captures=[]
    for src in sorted(sources):
        if src.is_symlink():raise RuntimeError('Do not follow a source symlink into an unknown scope')
        data=src.read_bytes();dst=snapshot/src.relative_to(ROOT);dst.parent.mkdir(parents=True,exist_ok=True)
        with dst.open('xb') as stream:stream.write(data)
        captures.append({'source':str(src.relative_to(ROOT)),'snapshot':str(dst.relative_to(ROOT)),'bytes':len(data),'sha256':hashlib.sha256(data).hexdigest()})
    def frozen(path):return snapshot/path.relative_to(ROOT)
    observations={'baseline':baseline,'branch':branch,'initial_pinned_source_hashes_now':{p:sha(ROOT/p) for p in pins['input_sha256']},'run_input_mismatches':[]}
    for file in sorted((SCRATCH/'runs').glob('*/prelaunch.json')):
        record=read(frozen(file))
        for rel,expected in record.get('input_sha256',{}).items():
            path=ROOT/rel;actual=sha(path)
            if actual!=expected:observations['run_input_mismatches'].append({'run':file.parent.name,'path':rel,'expected':expected,'actual':actual})
    (snapshot/'integrity_operands.json').write_text(json.dumps(observations,indent=2)+'\n')
    if baseline!=pins['baseline_HEAD'] or branch!='ledger-v3-rebuild' or observations['initial_pinned_source_hashes_now']!=pins['input_sha256'] or observations['run_input_mismatches']:
        raise RuntimeError('Pinned source mismatch; raw snapshot preserved, no seal claimed')
    runs=[]
    for folder in guardfolders:
        f=frozen(folder);invocation=read(f/'invocation.json') if (f/'invocation.json').exists() else None
        outcome=read(f/'outcome.json') if (f/'outcome.json').exists() else None
        samples=[];parse_errors=[]
        if (f/'resource-samples.jsonl').exists():
            for n,line in enumerate((f/'resource-samples.jsonl').read_text().splitlines()):
                try:samples.append(json.loads(line))
                except json.JSONDecodeError:parse_errors.append({'line':n+1,'raw':line})
        command=[] if invocation is None else invocation['command'];wl=any('wolframscript' in str(x) for x in command)
        diagnostics={name:[line for line in (f/name).read_text(errors='replace').splitlines() if '::' in line] if wl and (f/name).exists() else [] for name in ['stdout','stderr']}
        status='refused_before_scientific_child' if invocation is None else ('running_at_snapshot' if outcome is None else ('terminal_exit_zero' if outcome['exitCode']==0 else 'terminal_nonzero'))
        runs.append({'guard_directory':str(folder.relative_to(ROOT)),'frozen_guard_directory':str(f.relative_to(ROOT)),'status':status,'invocation':invocation,'outcome':outcome,'limitsVerified':None if outcome is None else outcome.get('limitsVerified'),'limit_validation':read(f/'limit-validation.json') if (f/'limit-validation.json').exists() else None,'effective_limits':read(f/'effective-limits.json') if (f/'effective-limits.json').exists() else None,'duration_validation':read(f/'duration-validation.json') if (f/'duration-validation.json').exists() else None,'sampledPeakBytes':max((int(v['memory.current']) for v in samples),default=None),'kernelHwmBytes':max((int(v['memory.peak']) for v in samples),default=None),'measuredSwapBytes':max((int(v['memory.swap.current']) for v in samples),default=None),'sample_parse_errors':parse_errors,'is_Wolfram':wl,'literal_double_colon_lines':diagnostics})
    launchers=[]
    for folder in sorted((SCRATCH/'runs').iterdir()):
        if not folder.is_dir() or not (folder/'prelaunch.json').exists():continue
        f=frozen(folder);done=read(f/'completion.json') if (f/'completion.json').exists() else None
        launchers.append({'name':folder.name,'prelaunch':read(f/'prelaunch.json'),'completion':done,'guard_command':read(f/'guard_command.json') if (f/'guard_command.json').exists() else None,'status':'terminal' if done is not None else ('started_guard_nonterminal' if (f/'guard_command.json').exists() else 'waiting_before_guard_launch')})
    counts={key:sum(r['status']==key for r in runs) for key in ['terminal_exit_zero','terminal_nonzero','refused_before_scientific_child','running_at_snapshot']}
    waiting=[v['name'] for v in launchers if v['status']=='waiting_before_guard_launch'];peak=max(r['kernelHwmBytes'] or 0 for r in runs);sampled=max(r['sampledPeakBytes'] or 0 for r in runs);swap=max(r['measuredSwapBytes'] or 0 for r in runs)
    cleanwl=[r['guard_directory'] for r in runs if r['is_Wolfram'] and r['status']=='terminal_exit_zero' and not any(r['literal_double_colon_lines'].values())]
    run_summary=f"{len(runs)} guarded attempts: {counts['terminal_exit_zero']} exit 0, {counts['terminal_nonzero']} terminal nonzero, {counts['refused_before_scientific_child']} pre-child refusals, {counts['running_at_snapshot']} running at snapshot; {len(waiting)} launcher waiting before guard admission. Sampled peak {sampled} bytes; kernel HWM {peak} bytes; measured swap {swap} bytes. No wall, CPU or inactivity deadlines were requested."
    short=f'''# Path A Stage A1 — incomplete, evidence preserved

Baseline **`{baseline}`**, branch `ledger-v3-rebuild`. No new commit.

Clean independent Wolfram verification now covers the form factors, full 10-component metric polarization, updated dimensions and sharp-cutoff scalar finite contours. All 300 Python/Wolfram tensor differences and 38 four-component dimensional residuals are zero. Nine completed Wolfram jobs have zero kernel messages, including all four P2 mass preparations.

The 4D sweep covers **64 preparations × 97 momenta**, at 70 decimal working precision. Bilayer results cover three epsilon values, both leaflet windows, all 16 population preparations and four meshes, including an analytic infinite smooth-KK-tail enclosure. The R2 exterior calculation supplies 439 distinct sheet/channel bounds (nine duplicate sheets); **interior/global pole counts remain unfinished**.

For R1, one massless minimal scalar, spin 2, the first physical-sheet pole is `z/Lambda² = 8.5292556416360041313427664030460823838773076698 + 21.828761596343159991761956492166190751508694699524 i`. Independent finite contour counts are **1, 3, 6**. A separate asymptotic remainder argument establishes an infinite sequence with unbounded positive Im(omega): the ordinary retarded Bromwich inverse of finite exponential order does not exist for this preparation. This does not complete the remaining census.

All **32 P2 regulator/mass cases** were independently compared. The physical proper-time sign is the authorized negation of the preserved positive-integral outputs; bounds are unchanged. For massless bulk and PV(20,40), `|g_bulk| < 3.56800319825315038912837249701829920146110542515449417264401e-7` is the one-loop boundary. P1 independent verification is unfinished and its active job has emitted `NIntegrate::eincr`.

**Stop:** after an earlier preserved SymPy parser failure, the new interval census failed inside mpmath complex-interval `conjugate()`, before any winding count. The repository's second-method-failure rule applies. Running/queued Wolfram jobs and pinned sources remain untouched. The manifest is an immutable **incomplete snapshot**, not a completed Stage A1 seal.

{run_summary}

Read [methods](path_a_stage1_a1_methods.md), [retarded-domain derivation](path_a_stage1_a1_retarded_domain.md), [manifest](../../../research/pde_ledger_v3/_measurements/path_a_stage1_a1.json), and [inspected figure](figures/path_a_stage1_a1.png). Open: global first/adjacent-sheet census, spectral/dispersion closure, static potentials, remaining real-time responses, clean P1 and bilayer Wolfram verification. No commit, push, review, verdict or Stage A2 work.
'''
    methods=f'''# Stage A1 methods and explicitly incomplete coverage

## Baseline, preserved inputs and scope

The immutable baseline is `{baseline}` on `ledger-v3-rebuild`. The manifest embeds the original prelaunch commit/tree pins for Papers 1–5 (`356445e1`, `ba1431e7`, `54b09766`, `b1f8de4b`, `4a771f08`), Stages 1A–1E (`185ad1a7`) and B1–B3 (`645cfd86`, `9c444d7a`, `bd6919ee`). The initial pinned inputs and all per-run input pins were checked again without a mismatch. No preregistration contents, paused R4, blind R3 research, Stage A2, Paper 6, or galactic dark-matter work was accessed. R3 here means only the specified bilayer regulator. Runtime libraries and the guard's OS/accounting accesses are infrastructure; no external scientific source was consulted.

The parent and portal specifications supplied in the conversation are recorded in `path_a_stage1_a1_parent_config.json`. The original failed Wolfram scripts and their outputs remain unchanged. Fresh `_clean.wl` files omit the protected-symbol assignment and only read `$MessageList`. The previous incomplete manifest, reports and figure were preserved byte-for-byte under `_scratch/path_a_stage1_a1/prior_stop_snapshot/` before updating their current paths. No completed original SymPy, portal or spectrum calculation was replayed. New jobs are separately named and pinned.

## Exact kernels and the two derivations

All kernels use the supplied E2 conventions: substrate time, (+---), opposite-standard Lorentzian curvature, z=(omega/c)^2-k^2, Q²=-z. With h=hbar*c/(32*pi²), write A=h times the signed A1 proper-time moment, C=h times the integrated Weyl form factor and B=h times the integrated scalar-curvature form factor. The kernels are exactly K2=z(A/2+zC) and K0s=z(-A+6zB); Euclidean K2_E=-K2(-Q²), K0s_E=K0s(-Q²). The a0 cosmological tadpole is removed at flat vacuum. No adjustable counterterm or pole prescription was added.

For f(u)=integral_0^1 exp[-u alpha(1-alpha)] d alpha, the covariant route constructs Gaussian Duhamel insertions and signed bundle traces. The exact form factors are stored in `bv_sympy.json` and independently in `bv_wolfram_clean.json`. In a common compact notation:

```
scalar FW = (6 f + u - 6)/(12 u²)
scalar FR = [144 f u² xi² -72 f u² xi +9 f u² -144 f u xi
             +36 f u +60 f +144 u xi -26 u -60]/(288 u²)
Dirac FW  = -(3 f u +12 f -u -12)/(6 u²)
Dirac FR  = -(3 f u +30 f +2 u -30)/(36 u²)
Maxwell FW= (3 f u² +12 f u +12 f -10 u -12)/(12 u²)
Maxwell FR= -(3 f u² +12 f u -60 f -22 u +60)/(144 u²)
```

The master identity is 2u f'+(1+u/2)f=1. Exact Taylor coefficients recover:

| Field | A1 | b_W | b_R |
|---|---:|---:|---:|
| Scalar | 1/6-xi | 1/120 | (xi-1/6)²/2 |
| Dirac | 1/3 | 1/20 | 0 |
| Maxwell + FP ghosts | -2/3 | 1/10 | 0 |

The large-positive-u coefficients are obtained recursively and independently checked in Wolfram. They are not assumed uniform across complex Stokes sectors. Comparison to the saved E2 coefficients occurs only after the new raw expressions are emitted.

The direct route independently expands all ten symmetric metric Fourier vertices, contacts, spin/vector connections and curvature endomorphisms in a densitized flat-L2 operator. It retains the bubble, contact and volume subtraction separately, evaluates Gaussian loop moments and only then compares with Route A. Longitudinal entries are computed directly. Exact Ward contractions vanish. Independent Python/Wolfram 10×10 tensor differences give 300 zeros; all BV differences give zero. The first comparison utility failed because the identifier `ff` was parsed as SymPy's FallingFactorial. Its output is preserved. A separate successful comparator lexically maps that identifier before parsing and reuses the already completed BV comparison, without replaying either derivation.

The updated-parent dimensional audit gives 38 zero residual vectors in (M,L,T,Q); its independent Wolfram calculation also verifies the supplied SUSY factorization and zero mode. M_bulk is inverse length as authorized. The old mass-unit audit remains historical evidence, not a residual of the updated parent.

## Four-dimensional regulator/population sweeps

`kernel_algebra.json` derives alpha-polynomial representations with zero reconstruction residuals. With t=alpha(1-alpha), the spin-2 weights are (4t-1)²/24, -(4t-1)(8t+1)/12 and (8t²+8t-1)/6 for scalar, Dirac and Maxwell respectively. Their scalar-curvature partners and exact threshold primitives are recorded there. The curvature integral uses I0(x)=E1(x) for sharp proper time, or -sum C_a log(x_a) for PV/smooth windows. The EH moment uses I1(x)=exp(-x)-x E1(x), or sum C_a x_a log(x_a).

Gravity PV uses physical squared mass r=m²/Lambda² and regulator squared masses 2,4,6, with weights 1, -(r-4)(r-6)/8, (r-2)(r-6)/4, -(r-2)(r-4)/8. These cancel the zeroth, second and fourth mass moments. Smooth n=2 and n=3 use binomial signed mass shifts. Regulator thresholds remain explicitly labeled and are not called physical low-mass poles.

`euclidean_analytic.json` covers four 4D regulators, 16 population/mass/coupling preparations and 97 Q²/Lambda² values from 10^-6 to 10^6, at 70 decimal working precision. The code uses exact integrated logarithms, exact massless sharp hypergeometric masters and rescaled massive sharp quadrature. Independent saved moment integrals are compared rather than replayed. Sign crossings are refined and residues plus six momentum-dependent omega values are saved. Axis sign scans do not exclude tangential or complex zeros. The initial double-precision pilot develops cancellation artifacts in the R1 Dirac/Mix1 UV range; its raw candidate zeros are retained and are not promoted to physical results. The high-precision analytic calculation supersedes that pilot for numerical claims.

Examples from the primary data: R1 Dirac mass zero has a spin-2 Euclidean zero at Q²/Lambda²=3.72015015480360629879837677335545426566166279235076556214736, with residue*h*Lambda²=-22.938311400077077006457056512873925009661479287893486478585. R1 PathB has zeros at 0.224902586886313595595290661718974044666799446283686731567186 and 28.4976604792892501354889212009134233922343900886289286178158. R2b n=2 PathB has zeros at 0.415764502073324155776190248675617248765022917355984929614665 and 19338.0036271240744280250498618307582245195031065043497561622. These are finite-precision root estimates, not exact decimal identities. Their static transforms require a boundary prescription; no decaying Yukawa form is assigned.

## Bilayer spectra, refinement and the infinite smooth tail

The supplied weighted Friedrichs problem is used on the compact support. Scalar, paired-Dirac and Maxwell/Proca multiplicities are applied exactly as specified. The original FEM/Dirichlet-FD spectra and full discrete resolvent traces remain untouched. The smooth-window integral extends to s=0, so the original exp(-lambda_N)<10^-16 truncation does not bound the integrated KK tail.

The new comparison-potential construction bounds V=b''/b on each cell using exact critical-point isolation and 65-digit interval endpoints. A lower step potential uses the full Dirichlet interval; an upper step potential uses a shortened Dirichlet interval. Min-max ordering supplies lower/upper continuum eigenvalue brackets. Meshes 128,256,512,1024 and modes 0 through 80 are retained. Double-precision transfer-node brackets are independently checked at 80 digits. All recorded node-count discrepancy lists are empty. Transfer arithmetic is not itself an interval certificate. Numerical comparison-operator ground states are not silently replaced; the known exact physical zero mode is stated separately.

For positive modes n>N, V>=-2 gives lambda_n >= (pi/L)²(n+1)²-2. A shortened-interval trial space supplies the recorded upper quadratic comparison. Smooth-window bounds 1/(x+2)<=I1(x)<=1/x and 1/(x+2)²<=I0(x)<=1/x² turn monotone sum/integral estimates into an infinite-tail enclosure. N=20,40,80 tail bands are emitted before population weighting. The sharp tail is bounded exponentially. This is tail completion, not truncation at an allegedly exponentially small smooth remainder.

The new kernel envelopes cover all three epsilon values, both windows, 16 preparations, four meshes and 97 Q² values. The zero-mode 70-digit kernel is reused. Positive-mode curvature moments use adaptive floating quadrature with a separately reported error estimate; the final envelope is not a fully rigorous interval-quadrature certificate. At mesh 1024, massless scalar smooth A/(h*kappa²) lies in the saved estimated enclosures [0.3911931304391034,0.39208267438707667], [0.5741144100710847,0.576521982724719], [0.7795328342658137,0.783878918089395] for epsilon 0.1,0.01,0.001. Residual widths remain explicit. These bands do not establish exact R3 complex pole coordinates or complete spectral/time-domain results. The independent bilayer Wolfram verifier was already queued and remains preserved; no completion is inferred.

## Complex-plane evidence and retarded-domain obstruction

The R2 analytic exterior calculation uses convergent binomial/logarithm expansions with an explicit remainder at infinity, separately for physical and threshold-labeled adjacent sheets. It produces 439 distinct sheet/channel exterior bounds and nine identical-sheet records. All exterior certificates have positive margins; their largest radius is 1048576. This excludes zeros beyond the stated radii within the specified sheet model but does not count the interior zeros. Multiple thresholds yield distinct adjacent continuations; the record does not collapse them into an unlabeled universal second sheet.

The exact bank formulas were compared with complex evaluations at imaginary offsets 10^-20 and 10^-30. Across 8040 component differences the maxima are 2.951127892692007668241292671942317192896387074276245310006631505069947e-9 and 2.951127892692007668241292670851484731576566636076681879604805293320665e-19. These finite-offset differences decrease as expected; they are not winding counts. The interval-homotopy census emitted its small-circle and outer-arc operands, then failed in the installed mpmath complex-interval conjugation method. It produced no interior count. Neither the failed source nor its output has been changed or retried.

For one required sharp preparation, R1 massless minimal scalar spin 2, independent exact hypergeometric evaluators and direct logarithmic-derivative contour integrals give the physical-sheet pole and counts in the one-page report. The separate [retarded-domain note](path_a_stage1_a1_retarded_domain.md) proves an infinite physical-sheet sequence by an explicit Rouche remainder bound. It establishes unbounded positive Im(omega) for every fixed spatial momentum and therefore the absence of an ordinary Bromwich/Laplace retarded inverse of finite exponential order for that preparation. The numerical high-index evaluations support the bound. The additional Wolfram check of the uniform-bound constants is part of the queued bilayer verifier and is not claimed complete. The proof does not exclude other zeros and does not establish the corresponding conclusion for every population/window. No pole removal or substitute generalized-function prescription was introduced. This is a test of the specified induced-metric preparation, not a completed derivation of draining-mouth 0PN free fall in the production medium.

## Portal results and the corrected physical P2 sign

The preserved Python calculation covers both portals, all four bulk masses, four PV pairs and four proper-time cutoffs, at 40 and 60 decimal working precision. Direct P2 vertex/seagull Ward identities, zero photon mass and alpha_bulk=0 control identities are derived before integration. P1 PV regulates the dispersive bulk propagator; its proper-time parameter domain is s1+s2>=Lambda_pt^-2. P2 proper time regulates the full covariant operator. The physical photon speed shift is (delta Z_B-delta Z_E)/2 at one loop.

The originally supplied positive heat-integral P2 output is retained verbatim. The authorized physical convention is **Gamma_E=+hbar*c Tr ln P=-hbar*c integral ds/s Tr exp(-sP)**. `parent_audit_sympy.json` records the exact decimal unary negation of every preserved P2 proper-time coefficient. No integral was replayed. Absolute-value g boundaries and error magnitudes are unchanged. Independent Wolfram P2 calculations use the physical negative-heat sign directly. All 32 P2 mass/regulator cases are compared in `resumed_stop_summary.json`; maximum absolute coefficient difference is {summary['P2_summary']['maximum_absolute_coefficient_difference']}, maximum relative difference is {summary['P2_summary']['maximum_relative_coefficient_difference']}. Thus the weakest comparison is about 21 relative decimal digits, not a universal 60-digit accuracy claim. Working precision and quadrature estimates are not interval-error certificates.

For each saved coefficient d, Delta c/c=d*g_bulk²+O(g_bulk^4), so the one-loop boundary is sqrt(10^-15/abs(d)). The massless-bulk P2 PV(20,40) value is quoted in the short report. All signed coefficients and boundaries are retained, including regulator dependence. A computed boundary outside a perturbative coupling range does not establish higher-order control.

The covariant alpha=0 radial subtraction adds a symmetry-proven zero to the regulated speed difference, making the common Lorentz-covariant massless IR limit integrable. It is not an adjustable UV kinetic counterterm. The independent P1 Wolfram verification uses a different two-dimensional radial/Feynman-parameter integration. Its still-running mass-zero job emitted `NIntegrate::eincr`; that job cannot satisfy the zero-message condition. No warning was suppressed or allowed. Its source, partial JSON, output and guard remain untouched. Later P1 cases in the pre-existing serial batch have not been represented as completed.

## Stop, snapshot and remaining work

The repository instructs: “If the work turns into prerequisites for prerequisites, stop and report: a second method failure; a new sub-problem the directive did not name; a repair to a repair.” The preserved SymPy parser failure and the new mpmath interval-conjugation exception trigger that stop. The active P1 warning is an additional verification failure. A possible future compatibility correction is an explicitly constructed `iv.mpc(z.real, -z.imag)` in a fresh pinned verifier, not a modification of the failed source. A separately authorized P1 quadrature reformulation would also be needed; suppressing messages or accepting a nonzero-message run would not meet the task. No such repair or retry was launched after the stop.

{run_summary}

Completed Wolfram jobs with no `::` lines: {len(cleanwl)}. Limits are verified for every terminal started job; the active job has no final `limitsVerified` verdict. Its current enforcement records are retained. Each guard uses the pooled registry, individual memory cap and zero swap, with no requested wall/CPU/inactivity deadlines. Duration records show RuntimeMaxUSec=infinity and Restart=no. The guard does not separately serialize inherited RLIMIT_CPU; no unsupported assertion about an unrecorded inherited setting is made. Wolfram jobs use the serial lock and 64-task cap after the authorized initial stalled-run stop.

The snapshot copies every enumerated generated script, data file, guard record, launcher receipt and report. Each copy has a SHA-256; the manifest has a separate sidecar. Active files can subsequently change at their original paths, so **only the frozen copies are sealed**. This is an incomplete evidence snapshot as of {started}, not the requested completed Stage A1 manifest. The existing live Wolfram job and queued verifier have not been killed or edited.

Still unfinished: interior/global first- and adjacent-sheet pole census and full root/residue/omega catalogs; R3 complex continuation and KK-sheet control; spectral-density grids and dispersion/sum-rule closure; static Phi/Psi transforms with appropriate treatment of Euclidean poles; all remaining retarded impulse responses and independent time-domain comparisons; clean P1 and bilayer Wolfram verification. The sharp scalar domain obstruction is an actual result, not a replacement for those missing computations. No gate/clearance verdict, review launch, commit, push or Stage A2 activity is included.
'''
    (REPORTS/f'{P}.md').write_text(short);(REPORTS/f'{P}_methods.md').write_text(methods)
    reportfiles=[REPORTS/f'{P}.md',REPORTS/f'{P}_methods.md',REPORTS/f'{P}_retarded_domain.md',REPORTS/'figures'/f'{P}.png']
    for src in reportfiles:
        dst=snapshot/src.relative_to(ROOT);dst.parent.mkdir(parents=True,exist_ok=True);data=src.read_bytes()
        with dst.open('xb') as stream:stream.write(data)
        captures.append({'source':str(src.relative_to(ROOT)),'snapshot':str(dst.relative_to(ROOT)),'bytes':len(data),'sha256':hashlib.sha256(data).hexdigest()})
    (snapshot/'capture_index.json').write_text(json.dumps(captures,indent=2)+'\n')
    artifacts=[{'path':str(p.relative_to(ROOT)),'bytes':p.stat().st_size,'sha256':sha(p)} for p in sorted(snapshot.rglob('*')) if p.is_file()]
    manifest={'schema':'path_a_stage1_a1.incomplete-resumed-stop-snapshot.v2','snapshot_started_utc':started,'sealed_utc':now(),'stage_complete':False,'status':'stopped_at_second_resumed_implementation_failure','baseline_HEAD':baseline,'branch':branch,'initial_prelaunch_pins':pins,'immutable_input_checks':observations,'authorized_parent':read(TOOLS/f'{P}_parent_config.json'),'guarded_run_records':runs,'launcher_records':launchers,'run_summary':run_summary,'run_counts':counts,'waiting_launchers':waiting,'clean_completed_Wolfram_runs':cleanwl,'figure_visual_inspection':visual,'frozen_source_map':captures,'artifacts':artifacts,'live_work_preserved':True,'incomplete_components':['global first/adjacent-sheet census and pole catalog','R3 complex kernels and sheets','spectral densities and dispersion closure','static potentials','remaining retarded responses and independent time-domain checks','clean P1 and bilayer Wolfram verification'],'seal_scope':'Only immutable snapshot copies are hashed. Original live outputs may change. This is not a complete Stage A1 seal. The manifest hash is in its sidecar; self-referential hashing is not attempted.'}
    path=ROOT/'research/pde_ledger_v3/_measurements'/f'{P}.json';path.write_text(json.dumps(manifest,indent=2)+'\n');path.with_suffix('.json.sha256').write_text(sha(path)+'  '+path.name+'\n')
    print(json.dumps({'manifest':str(path),'manifest_sha256':sha(path),'snapshot_artifacts':len(artifacts),'stage_complete':False,'run_summary':run_summary,'waiting_launchers':waiting,'short_report_words':len(short.split())}),flush=True)


if __name__=='__main__':main()
