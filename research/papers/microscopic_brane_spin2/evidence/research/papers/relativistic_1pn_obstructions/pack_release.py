#!/usr/bin/env python3
"""Deterministic allowlisted release. Never stages, commits or executes evidence."""
import argparse,hashlib,json,zipfile
from pathlib import Path
ROOT_FILES=['README.md','REPRODUCIBILITY.md','LITERATURE.md','LITERATURE_VERIFICATION.json','references.bib','requirements.txt','manuscript.tex','appendices.tex','manuscript.pdf','numbers.tex','NUMBER_PROVENANCE.json','number_selection.json','SOURCE_MANIFEST.json','SOURCE_SELECTION.json','PARAMETER_LEDGER.json','NOTATION.json','OBSERVATIONAL_INPUTS.json','EQUATIONS.json','STAGE2_DISPLAY_INVENTORY.json','CLAIM_EVIDENCE.json','CLAIM_EVIDENCE.md','OUTLINE.md','snapshot_baseline.py','prepare_numbers.py','equation_catalog.py','build_tables.py','build_claims.py','render_figures.py','build_paper.py','reproduce.py','capture_verification.py','record_visual_review.py','validate_package.py','pack_release.py','standalone_check.py','scripts/s11c_guarded_run.py','reviews/round1_opus_report.md','reviews/ROUND1_DISPOSITION.md','reviews/ROUND1_NUMERIC_NOTES.json','reviews/BOUNDARY_RECORD.json','reviews/round2_opus_report.md','reviews/ROUND2_DISPOSITION.md','reviews/external_physics_report.md','reviews/PATH1_DISPOSITION.md','reviews/ai_physics_review_round2.md','reviews/FINAL_POLISH_DISPOSITION.md','reviews/FINAL_POLISH_INPUTS.json']
CALC=['verify_sympy.py','verify_wolfram.wl','verify_supplement_sympy.py','verify_supplement_wolfram.wl','verify_display_sympy.py','verify_display_wolfram.wl','prepare_dimension_spec.py','compare_engines.py','run_verification.py','verification_config.json','dimension_spec.json','README.md']
RESULTS=['sympy_corrected.json','wolfram_final.json','supplement_sympy_final.json','supplement_wolfram_complete.json','display_sympy_final.json','display_wolfram_final.json','verification_summary.json','VERIFICATION_RUNS.json']
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def payload(root):
 files=[root/p for p in ROOT_FILES]+[root/'calculations'/p for p in CALC]+[root/'calculations/results'/p for p in RESULTS]
 files +=[root/'evidence'/r['path'] for r in json.loads((root/'SOURCE_MANIFEST.json').read_text())['files']]
 for dirname,pattern in [('equations','*.tex'),('tables','*.tex'),('figures','*.pdf'),('figures','*.json')]:files+=list((root/dirname).glob(pattern))
 for p in ['validation/VALIDATION.json','validation/DISPLAY_COVERAGE.json','validation/DIMENSION_RESULTS.json','validation/VISUAL_REVIEW.json','build/manuscript.log','build/pdfinfo.txt','build/BUILD_RESULT.json','build/manuscript-extracted.txt']:
  files.append(root/p)
 for f in files:
  if not f.is_file() or f.is_symlink():raise RuntimeError('Missing or symlinked release file: '+str(f))
 return sorted(set(files),key=lambda p:str(p.relative_to(root)))
def main():
 p=argparse.ArgumentParser();p.add_argument('--input',required=True);p.add_argument('--output',required=True);a=p.parse_args();root=Path(a.input).resolve();out=Path(a.output).resolve();out.mkdir(parents=True,exist_ok=True);v=json.loads((root/'validation/VALIDATION.json').read_text())
 if v['failures']:raise RuntimeError('Validation has unresolved failures')
 visual=json.loads((root/'validation/VISUAL_REVIEW.json').read_text())
 if visual['pdf_sha256']!=sha(root/'manuscript.pdf') or not all(r['reviewed'] for r in visual['pages']) or [r['page'] for r in visual['pages']]!=list(range(1,v['counts']['pdf_pages']+1)):raise RuntimeError('Visual review does not cover this PDF')
 files=payload(root);manifest={'baseline':'e3c81cde406460a86b25678e42a64454a8d12e36','policy':'Only allowlisted artifacts; historical producers are immutable evidence and never executable build steps. Scratch and failed attempts excluded.','files':[{'path':str(f.relative_to(root)),'sha256':sha(f),'bytes':f.stat().st_size} for f in files]};m=(json.dumps(manifest,indent=2)+'\n').encode();(out/'PAYLOAD_MANIFEST.json').write_bytes(m);target=out/'paper3-e3c81cde.zip'
 with zipfile.ZipFile(target,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=9) as z:
  for name,blob in [(str(f.relative_to(root)),f.read_bytes()) for f in files]+[('PAYLOAD_MANIFEST.json',m)]:
   info=zipfile.ZipInfo(name,date_time=(2026,12,1,0,0,0));info.compress_type=zipfile.ZIP_DEFLATED;info.external_attr=0o100644<<16;z.writestr(info,blob)
 report={'archive':target.name,'sha256':sha(target),'payload_manifest_sha256':hashlib.sha256(m).hexdigest(),'files':len(files),'bytes':target.stat().st_size};(out/'RELEASE.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report))
if __name__=='__main__':main()
