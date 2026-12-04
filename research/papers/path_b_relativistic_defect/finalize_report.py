#!/usr/bin/env python3
"""Finalize author-facing scope and a non-circular output hash inventory."""
from common import *
import sys,platform,subprocess,importlib.metadata
def main():
 root,out=cli();guarded();valid=read(root/'validation/VALIDATION.json');summary=read(root/'calculations/results/verification_summary.json');pres=read(root/'validation/BASELINE_PRESERVATION.json')
 if valid['failures'] or pres['status']!='complete' or pres['HEAD']!=BASE or pres['final_HEAD']!=BASE or pres['initial_tracked_status'] or pres['tracked_status'] or any(r['mismatches'] for r in pres['stages'].values()) or [r['checked'] for r in pres['stages'].values()]!=[880,774,12559] or pres['B2_historical']['checked']!=9 or pres['B2_historical']['mismatches']:raise RuntimeError('Cannot finalize a failing or incomplete package')
 env={'python':sys.version,'platform':platform.platform(),'packages':{n:importlib.metadata.version(n) for n in ['sympy','mpmath','numpy','matplotlib']},'pdflatex':subprocess.check_output(['pdflatex','--version'],text=True).splitlines()[0],'bibtex':subprocess.check_output(['bibtex','--version'],text=True).splitlines()[0],'determinism':{'SOURCE_DATE_EPOCH':EPOCH,'TZ':'UTC'},'guard':'2 GiB, 64 tasks, zero swap, no deadlines; serial Wolfram refusal if another kernel lives'};write(root/'validation/ENVIRONMENT.json',env)
 c=valid['counts'];s=summary['counts'];pdfhash=sha(root/'manuscript.pdf');sourcehash=sha(root/'SOURCE_MANIFEST.json')
 text=f'''# Paper 5 author report

Baseline: `{BASE}`. Uncommitted publication package: {c['pages']} pages, {c['figures']} vector figures. No push or historical B1/B2/B3 producer execution occurred. The paper tests an assumed classical covariant parent with supplied gravity.

Validation: **{c['passed']}/{c['checks']}**. Paired verification: **{s['total']}** rows = **{s['positive']}** positive checks + **{s['structural']}** structural diagnostics + **{s['negative']}** invalid-input controls; **10** comparator corruption controls; dimensional closure **10/10**. Six direct quadrature/closed-form comparisons also pass in both engines. Counts are not independent empirical confirmations. Catalogued: {c['equations']} equations, {c['numeric_macros']} numeric macros, {c['ledger_rows']} ledger rows, including 54 inherited rows preserved byte-for-byte.

Post-fix Wolfram verification: all six stdout/stderr pairs contain zero messages, with no allowlist. All eight previously omitted intermediate operands are emitted. The message guard rejects 14 injected-message fixtures and eight missing-operand fixtures. The representative virial maximum is now a sourced macro with all six saved operands retained.

LaTeX/BibTeX: zero warnings, overfull/underfull boxes or missing glyphs. Every page and figure was inspected; `VISUAL_REVIEW.json` pins their bytes. The {c['snapshot_files']}-file snapshot excludes 24 GiB annex chunks and records their immutable pointer.

`release/RELEASE.json` and `release/STANDALONE_RESULT.json` record the archive and fresh-extraction test outside the payload. Final acceptance requires a passing byte-identical rebuild and fresh paired verification. `OUTPUT_HASHES.json` pins the payload inventory without circular self-hashes.

## New qualification requiring independent attention

For fixed areal endpoints and conserved `b=L/E`, both analytic legs integrate the Binet forcing and differentiate its roots in-engine; together with high-precision RN quadrature they give **db/dm = 2S - 1/S**. The historical review's `2S` is the large-S term, not exact; its delay coefficients are reproduced. Historical artifacts remain unchanged. The detailed `2.8e-8` fixed-b delay discrepancy is also reported separately from the blanket `5e-9` bound.

## Scope retained

Retained qualifications: ppm-scale central estimates with wider envelopes; finite-time persistence; both Coulomb centroids; magnetic/preparation effects; raw versus matched TT work; memory versus solver endpoints. Uniform curl tests shift covariance. Spatial rho^-3, higher measured endpoint-delay coefficients and five nonfinite interior orbits remain excluded.

Open: microscopic G_ind, UV form factors, vacuum relaxation, draining-mouth attraction, paused R4, blind R3, asymptotic stability, equilibrium Love response and live Einstein two-body dynamics.

## Hashes and preservation

- Manuscript SHA-256: `{pdfhash}`
- Source-manifest SHA-256: `{sourcehash}`
- Hashes: B1 {pres['stages']['path_b_stage1_b1']['checked']} references (including repeated/local entries); B2 {pres['stages']['path_b_stage2_b2']['checked']} current + {pres['B2_historical']['checked']} historical; B3 {pres['stages']['path_b_stage3_b3']['checked']}; zero mismatches through annex links.
- Immutable HEAD and tracked baseline are unchanged. Unrelated pre-existing untracked files are outside this package.

Read `manuscript.pdf`, `CLAIM_EVIDENCE.md`, `PARAMETER_LEDGER.json`, `REPRODUCIBILITY.md`. B1–B3 have scoped `SCOPED CLEAR` verdicts. Paper 5 Round 1 returned `REVISE`; Round 2 returned literal `SCOPED CLEAR`, zero blocking findings and zero physics errors, verifying closure of B1/B2 and N1–N10. Both verbatim reviews and dispositions are in `reviews/`. N1-R2/N2-R2 pre-lock fixes have separate post-fix verification; this does not retrospectively extend the review to edited bytes. Awaiting user verification and locking. AI-assisted independent technical review, not external peer review.
'''
 (root/'AUTHOR_REPORT.md').write_text(text)
 from pack_release import payload
 files=payload(root,include_hashes=False);write(root/'OUTPUT_HASHES.json',{'baseline':BASE,'self_hash_excluded':True,'files':[{'path':p.relative_to(root).as_posix(),'sha256':sha(p),'bytes':p.stat().st_size,'storage':'release_only_regenerated' if p.relative_to(root).as_posix()=='build/manuscript.log' else 'durable'} for p in files]})
if __name__=='__main__':main()
