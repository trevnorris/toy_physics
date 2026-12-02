#!/usr/bin/env python3
"""Write the adjacent report for the exact tested three-item polish archive."""
import argparse,json,hashlib,shutil,re
from pathlib import Path

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
 p=argparse.ArgumentParser();p.add_argument('--input',required=True);p.add_argument('--output',required=True);a=p.parse_args();root=Path(a.input);report=Path(a.output)
 v=json.loads((root/'validation/VALIDATION.json').read_text());s=json.loads((root/'_scratch/standalone-final3/STANDALONE_RESULT.json').read_text());release=json.loads((root/'release/RELEASE.json').read_text())
 if v['failures'] or s['failures']:raise RuntimeError('Unresolved validation or standalone issue')
 if s['archive_sha256']!=sha(root/'release'/release['archive']):raise RuntimeError('Standalone report refers to another archive')
 if s['counts']['fresh_paired'] is not None:raise RuntimeError('This polish must not rerun CAS')
 shutil.copyfile(root/'_scratch/standalone-final3/STANDALONE_RESULT.json',root/'release/STANDALONE_RESULT.json')
 logs=root/'_scratch/s11c/final3-standalone';execution={key:json.loads((logs/(key+'.json')).read_text()) for key in ['invocation','outcome','effective-limits','duration-validation']};execution['literal_stdout']=(logs/'stdout').read_text();execution['literal_stderr']=(logs/'stderr').read_text();(root/'release/STANDALONE_EXECUTION.json').write_text(json.dumps(execution,indent=2)+'\n')
 hashes={name:sha(root/name) for name in ['manuscript.pdf','release/paper3-e3c81cde.zip','SOURCE_MANIFEST.json','SOURCE_SELECTION.json','release/PAYLOAD_MANIFEST.json','calculations/results/verification_summary.json','reviews/round1_opus_report.md','reviews/round2_opus_report.md','reviews/external_physics_report.md','reviews/ai_physics_review_round2.md']};(root/'OUTPUT_HASHES.json').write_text(json.dumps(hashes,indent=2)+'\n')
 c=v['counts'];b=c['paired_by_class'];l=c['paired_by_layer'];nledger=len(json.loads((root/'PARAMETER_LEDGER.json').read_text())['rows']);nnotation=len(json.loads((root/'NOTATION.json').read_text())['rows'])
 scope=re.search(r'\*\*Literal Scope Statement:\*\* \*"(.*?)"\*',(root/'reviews/round2_opus_report.md').read_text(),re.S)[1]
 text=f'''# Paper 3 — final three-item polish author report

Completed the three requested corrections inside Paper 3: removed review/process metadata from the appendices, converted the solar bound to standard PPN normalization, and rounded the density ratios appropriately. Scientific inputs remain immutable `e3c81cde406460a86b25678e42a64454a8d12e36`; HEAD remains prior Option B commit `93383407810518ed85c40ecd66ce89da34ddcb58`. This revision is uncommitted. No protected-file edits, historical replay, paired CAS rerun, B1913 mass rerun, R4 continuation, blind R3 access, commit or push. The pre-existing protected-note diff remains unchanged.

Read [manuscript](manuscript.pdf), [three-item dispositions](reviews/FINAL_POLISH_DISPOSITION.md), [latest AI-assisted physics review](reviews/ai_physics_review_round2.md) and [archive](release/paper3-e3c81cde.zip).

- Build: **{c['pdf_pages']} pages, {c['vector_figures']} vector figures**, all visually inspected; zero LaTeX warnings/errors or overfull boxes. {c['display_equations']} displays; {c['number_macros']} number macros; {c['claims']} claims; {nledger} ledger rows; {nnotation} notation rows.
- Retained paired strata: **{b['derived_algebra']} algebraic / {b['numerical_quadrature']} quadrature / {b['shared_formula_evaluation']} shared-formula / {b['structural_or_convention']} structural / {b['dimensional_component']} dimensional components**. Existing total {c['paired_records']}/{c['paired_records']}; layers {l['core']}/{l['supplement']}/{l['display']}. Calculation sources, configuration and selected outputs are unchanged; no fresh CAS execution or independent-proof count implied.
- Checks: **{c['passed']}/{c['checks']} package; {s['counts']['passed']}/{s['counts']['checks']} standalone**. All {release['files']} payload files verified; PDF and generated artifacts rebuild byte-for-byte. Standalone omitted `--verify`, as requested. Retained coverage: {c['positive_dimensions']} positive dimensions + {c['invalid_controls']} invalid controls; {c['inherited_dimensions_recomputed']} inherited expressions; {c['symbols']} names; {c['source_files']} sources; {c['stage1_pins']} + {c['stage2_pins']} historical pins. All new build/validation operations guarded: zero swap, no deadlines.

PDF SHA-256: `{hashes['manuscript.pdf']}`

ZIP SHA-256: `{hashes['release/paper3-e3c81cde.zip']}`

The supplied Claude reports are **AI-assisted physics reviews, not external peer review**. The latest literal recommendation is **“accept as a technical record after three small fixes”**, scoped to the pre-polish manuscript. Its three findings are implemented here and await checking. The older review bytes remain pinned under their original filename; that filename does not imply external peer-review status. The standard-PPN solar bound is now **2.4e−7**, twice Nordtvedt's printed bound, with Freire–Wex normalization documentation. Density ratios display about **6×10^29 / 6×10^31**, retaining exact literals in provenance. No physics conclusion changes.

The distinct historical Opus AI-assisted Round 2 verdict is **SCOPED CLEAR**. Literal scope statement, referring to its **pre-polish** revision, not the current package or external peer review:

> "{scope}"

**Open:** checking of the current corrections remains pending; no new review verdict is claimed. Companion archival DOIs and the B1913 mass update remain deferred. Microscopic constraints, background-vacuum decoupling, radiative Lorentz protection, strong-field sensitivities and complete 2PN dynamics remain unperformed obligations. Source access limits are explicit in `LITERATURE.md`; full hashes are in `OUTPUT_HASHES.json`.
'''
 report.write_text(text);print(json.dumps({'report':str(report),'pdf_pages':c['pdf_pages'],'package_checks':c['checks'],'standalone_checks':s['counts']['checks'],'hashes':hashes}))
if __name__=='__main__':main()
