#!/usr/bin/env python3
"""Seal the incomplete A1 input-audit record after terminal guarded outcomes.

Mechanical bookkeeping only: hashes, saved JSON operands, and resource receipts.
The manifest is explicitly incomplete; no clearance or gate verdict is emitted.
"""
import hashlib
import json
from pathlib import Path
from datetime import datetime, timezone

ROOT = Path(__file__).resolve().parents[3]
PREFIX = 'path_a_stage1_a1'
SCRATCH = ROOT/'_scratch'/PREFIX
DATA = ROOT/'research/pde_ledger_v3/_measurements'/f'{PREFIX}_data'
REPORTS = ROOT/'software/stage1_solver/reports'


def read(path):
    return json.loads(path.read_text())


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def artifact(path):
    return {'path': str(path.relative_to(ROOT)), 'bytes': path.stat().st_size, 'sha256': sha(path)}


def main():
    pins = read(SCRATCH/'prelaunch_pins.json')
    py = read(DATA/'input_audit_sympy.json')
    comparison = read(DATA/'comparison.json')
    run_records = []
    refused = read(SCRATCH/'sympy_completion.json')
    refused.update(status='admission_refused_before_scientific_child', limitsVerified=False,
                   sampledPeakBytes=None, kernelHwmBytes=None, measuredSwapBytes=None,
                   failure_stderr=(SCRATCH/'sympy_launcher.stderr').read_text())
    run_records.append(refused)
    for name in ('sympy', 'wolfram', 'compare'):
        folder = ROOT/'_scratch/s11c'/f'{PREFIX}_input_{name}_host'
        invocation, outcome = read(folder/'invocation.json'), read(folder/'outcome.json')
        samples = [json.loads(line) for line in (folder/'resource-samples.jsonl').read_text().splitlines()]
        run_records.append({'name': name, 'invocation': invocation, 'outcome': outcome,
            'limitsVerified': outcome['limitsVerified'],
            'effective_limits': read(folder/'effective-limits.json'),
            'duration_validation': read(folder/'duration-validation.json'),
            'sampledPeakBytes': max(int(row['memory.current']) for row in samples),
            'kernelHwmBytes': max(int(row['memory.peak']) for row in samples),
            'measuredSwapBytes': max(int(row['memory.swap.current']) for row in samples),
            'CPU_deadline_requested': None,
            'stdout': artifact(folder/'stdout'), 'stderr': artifact(folder/'stderr'),
            'literal_stdout_lines': (folder/'stdout').read_text().splitlines()})
    raw_state = {'run_records': run_records, 'pins': pins,
                 'input_current_hashes': {p: sha(ROOT/p) for p in pins['input_sha256']}}
    # Record every operand before validating the sealing prerequisites.
    (SCRATCH/'seal_operands.json').write_text(json.dumps(raw_state, indent=2)+'\n')
    if raw_state['input_current_hashes'] != pins['input_sha256']:
        raise RuntimeError('Pinned input changed; refusing to seal')
    if any(r['outcome']['exitCode'] != 0 or not r['limitsVerified'] for r in run_records[1:]):
        raise RuntimeError('Nonzero or unverified guarded outcome; refusing completed-audit seal')
    peak = max(r['kernelHwmBytes'] for r in run_records[1:])
    sampled = max(r['sampledPeakBytes'] for r in run_records[1:])
    exact_count = len(comparison['exact_comparisons'])
    exact_differences = [r['difference'] for r in comparison['exact_comparisons']]
    message_obs = comparison['wolfram_message_observation']
    run_summary = f'3 completed guarded jobs; 1 pre-child admission refusal; 2 GiB caps; maximum sampled memory {sampled} bytes; maximum kernel HWM {peak} bytes; measured swap 0 bytes; no requested wall/CPU/inactivity deadlines.'
    summary = f'''# Path A Stage A1 — incomplete; required definitions unresolved

Baseline: `{pins['baseline_HEAD']}` on `ledger-v3-rebuild`. No new commit.

Completed only the input audit: dimensional operands, the prescribed wall's static equation and first integral, fixed Pauli–Villars moment cancellation, and massless EH regulator moments. Independent SymPy and Wolfram scripts produced {exact_count} paired algebraic rows; their saved differences are `{exact_differences}`. This is not the requested BV/Feynman dual derivation.

The literal bulk scan is dimensionally ambiguous: with `M_bulk` a mass, `M_bulk/Lambda` has residual `(1,1,0,0)` in `(M,L,T,Q)`. Treating `M_bulk` as an inverse length instead gives `(-2,-2,0,0)` for the dispersion's mass term. `M_bulk c/(hbar Lambda)` is dimensionless; it is recorded as a candidate interpretation and has not been substituted. The remaining 27 of 29 audit rows have zero residual, including this candidate; this does not establish all-stage dimensional closure.

The supplied dispersion does not define the portal interaction, field types, or normalization of `g_bulk`, so it does not determine a one-loop kinetic correction or coupling threshold. The supplied bilayer action contains theta and a gauge field, with no Dirac localization operator or complete mapping to the seven matter populations. Its scalar fluctuation potential tends to `(1+epsilon)/ell_0^2`; a full-real-line scalar spectral treatment must address bulk scattering states as well as bound states.

Measured massless `I1/Lambda^2`: sharp `1`; PV `{py['I1_PV_massless']['quadrature']}`; smooth n=2 `{py['I1_smooth_n2']['quadrature']}`; smooth n=3 `{py['I1_smooth_n3']['quadrature']}`. These are EH moments, not nonlocal metric kernels or pole/stability measurements.

{run_summary} Wolfram message count: `{message_obs['kernel_record']['count']}`; stdout lines containing `::`: `{len(message_obs['stdout_double_colon_lines'])}`.

Read [methods](path_a_stage1_a1_methods.md), [manifest](../../../research/pde_ledger_v3/_measurements/path_a_stage1_a1.json), and [figure](figures/path_a_stage1_a1.png). The figure shows only the input audit. Full form factors, both polarization routes, KK spectra, complex poles, spectral densities, potentials, real-time responses and the Lorentz threshold remain uncomputed. Required input: explicit portal action, R3 matter/localization prescription, and bulk mass convention. Locked work was not edited or replayed; no review, commit, push, clearance or gate verdict was produced.
'''
    methods = f'''# Stage A1 input-audit methods and limits

## Scope and immutable baseline

The requested deliverable was the full `P4-Path-A-form-factor` Stage A1 package. This record is an incomplete input audit, stopping at missing model definitions rather than choosing an additional interaction. Baseline `{pins['baseline_HEAD']}` was recorded before the first launch. The manifest contains full commit and tree identifiers for Papers 1–5, Stages 1A–1E and B1–B3, plus SHA-256 pins for all initial scripts and the two named E2 convention sources. The three forbidden preregistration documents were not opened, searched internally, read or diffed. No scientific document outside the repository was consulted. The explicitly required guard and runtimes use their normal OS/library and machine-wide registry files. Paused R4 and blind R3 research were not used; R3 below means only the regulator named in this task.

## Dimensional audit

Dimension vectors use `(M,L,T,Q)`, substrate time t, and `x0=c t`. The audit retains `[Lambda]=L^-1`, `[s]=L^2`, `[A]=M L T^-2`, `[B]=[C]=M L^3 T^-2`, and `[K]=M L^-1 T^-2`. For the five-dimensional action with the stated `dt d^3x dw` measure, `[f0^2]=M T^-2`. The gauge units shown assume `q integral A_M dx^M` has action units, yielding `[Z0]=M^-1 L^-2 Q^2`. This is a declared gauge normalization, not an inferred material coupling.

The Python script emits both sides and their differences for 29 dimension rows, including two incompatible literal readings of the bulk mass and one candidate conversion. Wolfram independently constructs the principal dimensions and the two incompatible residuals. Zero residuals cannot be claimed for the task as literally written. No unit conversion has been silently applied to a physical run.

## Exact supplied-wall checks

The SymPy route uses `v=cot(theta/2)` and the algebraic consequences of the prescribed sinh profile. The Wolfram route differentiates that profile in `y=kappa w`. Each evaluates the static Euler equation and first integral. Both raw residuals are retained. The constructed scalar second-variation potential is `(epsilon cos(theta0)+cos(2 theta0))/ell_0^2`; its asymptote is `(1+epsilon)/ell_0^2`. On an unbounded transverse coordinate this does not describe only a discrete KK tower. No KK eigenvalues, boundary-condition choice for additional matter, or grid convergence result is claimed.

The support condition for the given gauge window is `cos(theta0)<0`, or `|cot(theta0/2)|<1`. Its width divided by `ell_0` is `2 asinh(sqrt((1+epsilon)/epsilon))/sqrt(1+epsilon)`. The separately supplied `H_eff/ell_0=2 asinh(1/sqrt(epsilon))` is plotted alongside it. Their difference is not treated as an inconsistency or used to redefine either width.

## Regulator algebra and quadrature

For R2a the regulator squared masses are the fixed absolute values `{{2,4,6}} Lambda^2`; the physical squared mass is `r Lambda^2`. SymPy solves the three cancellation equations; Wolfram independently solves the 3-by-3 Vandermonde system. At `r=0` the signed weights including the physical field are `{{1,-3,3,-1}}`. At nonzero r the solved weights vary with r. No threshold has been labeled a metric pole.

The measured massless EH moment is `I1/Lambda^2=integral_0^infinity dt w(t)/t^2`, with sharp support t>=1. Smooth windows use `(1-exp(-t))^n`; the massless PV combination here is `(1-exp(-2t))^3`. Mpmath integrates stable `expm1` forms at 80 decimal working precision. Wolfram evaluates the independently constructed logarithmic sums at 70-digit precision. The comparator records both displayed numerical operands and their differences without upgrading them to exact numeric equality.

The small-t window series are also retained. For n=2 the unsubtracted a0 integrand has power -1; the a1 and a2 integrands have powers 0 and 1. This observation introduces no counterterm: the task already specifies removing the flat a0 tadpole. No full nonlocal calculation has been performed.

## Missing definitions and continuation

A free bulk dispersion fixes a quadratic propagator denominator only. A brane self-energy additionally needs the brane and bulk spins, normalized kinetic terms, portal vertices, and the prescription defining the measured low-energy speed. The text supplies neither an interaction operator nor its normalization; a unique coefficient multiplying powers of `g_bulk` cannot be inferred. No sample portal was adopted.

The five-dimensional theta-plus-gauge action does not specify a Dirac field, its localization interaction, or how all seven four-dimensional matter populations are embedded and coupled to the metric. These must be fixed before population-dependent R3 KK loops are uniquely defined. A full-real-line theta fluctuation calculation also requires the scattering contribution; a finite-box discretization cannot silently replace it with a physical discrete tower. No new compactification or localization law was introduced.

Continuation requires the user to provide those definitions in a nonblinded input and clarify the bulk-mass scan units. The baseline, completed audit runs and raw records must be preserved; these runs must not be replayed. The one-shot launcher intentionally refuses an existing prelaunch record, and should not be rerun as a continuation command.

## Execution and provenance

{run_summary} The first sandbox attempt could not open the required host admission lock and started no scientific child. A separately recorded invocation with approved host access used the unchanged pooled guard. Wolfram ran serially, without suppressing messages or using an allowlist. Its kernel message list and stdout `::` scan are saved. No numerical integration was delegated to Wolfram in this small audit; the independent Wolfram numbers come from exact expressions.

All scientific jobs emitted raw incremental JSON before integrity checks. The comparator generated the figure from saved audit operands, and its comparisons are not a substitute for the requested independent full polarization calculation. Each guard's invocation, effective limits, duration receipt, resource samples, child outcome, stdout/stderr hashes and literal relied-upon stdout lines are retained or referenced in the manifest. A separate SHA-256 sidecar seals the manifest because a manifest cannot contain its own SHA-256 hash. The sidecar is not included recursively in the manifest. No result has been assigned a clearance or gate verdict.
'''
    for filename, body in [(PREFIX+'.md', summary), (PREFIX+'_methods.md', methods)]:
        with (REPORTS/filename).open('x') as stream:
            stream.write(body)
    generated = set((ROOT/'software/stage1_solver/tools').glob(PREFIX+'_*'))
    generated.update(DATA.iterdir())
    generated.update(SCRATCH.rglob('*'))
    generated.update([REPORTS/(PREFIX+'.md'), REPORTS/(PREFIX+'_methods.md'), REPORTS/'figures'/(PREFIX+'.png')])
    for folder in (ROOT/'_scratch/s11c').glob(PREFIX+'_*'):
        generated.update(folder.rglob('*'))
    records = [artifact(p) for p in sorted(generated) if p.is_file()]
    manifest = {'schema': 'path_a_stage1_a1.incomplete-input-audit.v1',
        'sealed_utc': datetime.now(timezone.utc).isoformat(), 'stage_complete': False,
        'status': 'input_audit_complete_stage_A1_requires_model_definitions',
        'prelaunch_pins': pins, 'prelaunch_pins_file': artifact(SCRATCH/'prelaunch_pins.json'),
        'run_records': run_records, 'run_summary': run_summary,
        'coverage': py['coverage'], 'artifacts': records,
        'sealing': 'Artifact hashes cover listed files; a separate .json.sha256 sidecar seals this manifest.'}
    path = ROOT/'research/pde_ledger_v3/_measurements'/(PREFIX+'.json')
    with path.open('x') as stream:
        json.dump(manifest, stream, indent=2)
        stream.write('\n')
    with path.with_suffix('.json.sha256').open('x') as stream:
        stream.write(sha(path)+'  '+path.name+'\n')
    print(json.dumps({'manifest': str(path), 'stage_complete': False, 'run_summary': run_summary,
                      'artifacts': len(records)}), flush=True)


if __name__ == '__main__':
    main()
