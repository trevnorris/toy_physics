#!/usr/bin/env python3
"""Write the adjacent author report for the exact tested post-Round-2 polish archive."""
import argparse,json,hashlib,shutil,re
from pathlib import Path

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
 p=argparse.ArgumentParser();p.add_argument('--input',required=True);p.add_argument('--output',required=True);a=p.parse_args();root=Path(a.input);report=Path(a.output)
 v=json.loads((root/'validation/VALIDATION.json').read_text());s=json.loads((root/'_scratch/standalone-round2-polish/STANDALONE_RESULT.json').read_text());release=json.loads((root/'release/RELEASE.json').read_text())
 if v['failures'] or s['failures']:raise RuntimeError('Unresolved validation or standalone issue')
 if s['archive_sha256']!=sha(root/'release'/release['archive']):raise RuntimeError('Standalone report refers to another archive')
 shutil.copyfile(root/'_scratch/standalone-round2-polish/STANDALONE_RESULT.json',root/'release/STANDALONE_RESULT.json')
 logs=root/'_scratch/s11c/round2-polish-standalone';execution={key:json.loads((logs/(key+'.json')).read_text()) for key in ['invocation','outcome','effective-limits','duration-validation']};execution['literal_stdout']=(logs/'stdout').read_text();execution['literal_stderr']=(logs/'stderr').read_text();(root/'release/STANDALONE_EXECUTION.json').write_text(json.dumps(execution,indent=2)+'\n')
 hashes={name:sha(root/name) for name in ['manuscript.pdf','release/paper3-e3c81cde.zip','SOURCE_MANIFEST.json','SOURCE_SELECTION.json','release/PAYLOAD_MANIFEST.json','calculations/results/verification_summary.json','reviews/round1_opus_report.md','reviews/round2_opus_report.md']};(root/'OUTPUT_HASHES.json').write_text(json.dumps(hashes,indent=2)+'\n')
 c=v['counts'];b=c['paired_by_class'];l=c['paired_by_layer'];nledger=len(json.loads((root/'PARAMETER_LEDGER.json').read_text())['rows']);nnotation=len(json.loads((root/'NOTATION.json').read_text())['rows'])
 scope=re.search(r'\*\*Literal Scope Statement:\*\* \*"(.*?)"\*',(root/'reviews/round2_opus_report.md').read_text(),re.S)[1]
 text=f'''# Paper 3 — post-Round-2 polish author report

Completed the bounded N1–N6 polish inside Paper 3 against immutable `e3c81cde406460a86b25678e42a64454a8d12e36`. Uncommitted; no protected-file edits, historical replay, R4 continuation, blind R3 access or push. The pre-existing protected-note diff remains unchanged.

Read [manuscript](manuscript.pdf), [polish dispositions](reviews/ROUND2_DISPOSITION.md), [literal Round 2 report](reviews/round2_opus_report.md) and [archive](release/paper3-e3c81cde.zip).

- Build: **{c['pdf_pages']} pages, {c['vector_figures']} vector figures**, all visually inspected; zero LaTeX warnings/errors or overfull boxes. {c['display_equations']} displays; {c['number_macros']} number macros; {c['claims']} claims; {nledger} ledger rows; {nnotation} notation rows.
- Paired strata: **{b['derived_algebra']} algebraic / {b['numerical_quadrature']} quadrature / {b['shared_formula_evaluation']} shared-formula / {b['structural_or_convention']} structural / {b['dimensional_component']} dimensional components**. Total {c['paired_records']}/{c['paired_records']}; layers {l['core']}/{l['supplement']}/{l['display']}. No independent-proof count implied.
- Checks: **{c['passed']}/{c['checks']} package; {s['counts']['passed']}/{s['counts']['checks']} standalone**. All {release['files']} payload files verified; PDF and generated artifacts rebuild byte-for-byte; all six fresh scripts reproduce the paired expressions. {c['positive_dimensions']} positive dimensions + {c['invalid_controls']} invalid controls; {c['inherited_dimensions_recomputed']} inherited expressions; {c['symbols']} names; {c['source_files']} sources; {c['stage1_pins']} + {c['stage2_pins']} historical pins. Guarded throughout: zero swap, no deadlines, serialized Wolfram; comparator provenance included.

PDF SHA-256: `{hashes['manuscript.pdf']}`  
ZIP SHA-256: `{hashes['release/paper3-e3c81cde.zip']}`

Literal Round 2 verdict: **SCOPED CLEAR**. Literal scope statement, referring to the **pre-polish** revision:

> "{scope}"

**Open:** these N1–N6 edits are post-Round-2 polish awaiting **Round 3 verification**. That prior verdict is not clearance of the current edits. The previously documented scientific obligations and literature-access limits are unchanged. Full hashes are in `OUTPUT_HASHES.json`.
'''
 report.write_text(text);print(json.dumps({'report':str(report),'pdf_pages':c['pdf_pages'],'package_checks':c['checks'],'standalone_checks':s['counts']['checks'],'hashes':hashes}))
if __name__=='__main__':main()
