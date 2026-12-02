#!/usr/bin/env python3
"""Write audit handoff and a nonrecursive integrity index after local validation."""
from common import *

def main():
 root,out=cli();guarded();
 import sys,platform,subprocess,importlib
 environment={'python':sys.version,'platform':platform.platform(),'packages':{m:importlib.import_module(m).__version__ for m in ['sympy','mpmath','numpy','scipy','matplotlib','PIL']},'tools':{x:subprocess.check_output([x,'--version'],stderr=subprocess.STDOUT,text=True).splitlines()[0] for x in ['pdflatex','bibtex']}}
 write(root/'validation/ENVIRONMENT.json',environment)
 val=read(root/'validation/VALIDATION.json');assert not val['failures'];s=read(root/'calculations/results/verification_summary.json');b=read(root/'build/BUILD_RESULT.json')
 report=f'''# Paper 4 author handoff

Deliverable: a standalone, source-pinned Paper 4 manuscript and paired SymPy–Wolfram verification package, left uncommitted for orchestrator audit and fresh Round 3 non-author review.

Baseline: `{BASE}`. Structural reference: locked Paper 3, `54b09766`; companion Papers 1 and 2: `356445e1`, `ba1431e7`. The immutable source snapshot predates drafting. All 34 inherited ledger row objects remain byte-for-byte unchanged; {len(read(root/"PARAMETER_LEDGER.json")["rows"])-34} Paper 4 rows distinguish inputs, exclusions, conditional consequences and open obligations. No historical replay, held-out calculation, staging, commit or push occurred.

The paired suite passes **{s['total']} rows**: **{s['falsifiable_positive_checks']} positive finite checks** ({s['counts']['algebraic']} algebraic, {s['counts']['quadrature']} quadrature, {s['counts']['dimensional']} dimensional), **{s['structural_checks']} structural diagnostics**, and **{s['negative_controls']} negative controls** ({s['negative_control_counts']['dimensional']} corrupted dimension tables, {s['negative_control_counts']['mutation']} covering/spectral mutations). **{len(s['protocol_controls'])} comparator protocol controls** pass. Acceptance is recomputed from values and quadrature references/tolerances, with fixed per-prefix counts. Cross-engine agreement is not a second physical proof.

Five full heat-series residuals retain fractional powers. The doubled-normalization controls change leading integer coefficients; offset degeneracies instead expose half-integer terms. Wolfram evaluates the exact shifted Gaussian moments with an erfc primitive and integration-by-parts recurrence, then expands in positive square-root heat time. Seven completed outputs were preserved for the resumed suite. Selected tautological rows were removed earlier; dependent coefficients, endpoint arithmetic, branch substitutions, mixed-drain/vacuum responses, current elimination and D1 equality checks remain finite consistency checks, not independent derivations. The full PV density is tied to the polynomial actually integrated; its UV check covers only the leading asymptote. All runs use 2 GiB, zero swap, 64 tasks, no deadlines and sequential Wolfram kernels.

The **{b['pages']}-page** PDF and six vector figures have complete visual-layout coverage; the final LaTeX log has no warnings or overfull/underfull boxes. `validation/VALIDATION.json` records **{val['counts']['passed']} passing package checks**. `OUTPUT_HASHES.json` pins current outputs. The refreshed `release/paper4-185ad1a7.zip` requires its accompanying `release/STANDALONE_RESULT.json`: fresh extraction, byte-identical PDF/artifact rebuild and a fresh eight-program suite. That record stays outside its own archive to avoid recursive self-hashing.

Read `manuscript.pdf`, `reviews/ROUND2_DISPOSITION.md`, `calculations/results/verification_summary.json`, `PARAMETER_LEDGER.json`, `CLAIM_EVIDENCE.json` and `NUMBER_PROVENANCE.json`. Microscopic defect inertia/confinement/rim scaling, the full nonlocal spectrum and dynamical vacuum relaxation remain open; neither forward path nor held-out 2PN, R3 or paused R4 was executed.

Reviews are **AI-assisted independent technical reviews, not external peer review**. Historical literal scopes remain in `CLAIM_EVIDENCE.json`. The user reports that Round 2 found zero physics errors or number drift and closed B2/B3 and eight non-blocking notes, with literal verdict **REVISE** on the half-integer blind spot. The full review text was not supplied. This author response applies the requested repair and polish without upgrading that verdict. Fresh orchestrator audit and Round 3 clearance review remain pending.
'''
 (out/'AUTHOR_REPORT.md').write_text(report)
 # Do not include this index, archive files, transient build state or raw transcripts in its own hash domain.
 from pack_release import ROOT_FILES,CALC
 files=[root/f for f in ROOT_FILES if f!='OUTPUT_HASHES.json']+[root/'calculations'/f for f in CALC]
 for folder,pattern in [('calculations/results','*.json'),('figures','*.pdf'),('figures','*.json'),('tables','*.tex'),('validation','*.json')]:files+=list((root/folder).glob(pattern))
 files+=[root/f for f in ['build/BUILD_RESULT.json','build/manuscript.log','build/pdfinfo.txt','build/manuscript-extracted.txt']]
 write(out/'OUTPUT_HASHES.json',{'baseline':BASE,'scope':'Release outputs and author inputs, excluding this self-referential index and release directory. Immutable evidence hashes are in SOURCE_MANIFEST.json.','files':[{'path':str(f.relative_to(root)),'sha256':sha(f)} for f in sorted(set(files))]})
 print('Author report and output hashes finalized; archive handoff additionally requires standalone validation.')
if __name__=='__main__':main()
