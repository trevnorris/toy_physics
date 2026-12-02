#!/usr/bin/env python3
"""Deterministic allowlisted archive; no Git mutation or historical execution."""
from common import *
import zipfile
ROOT_FILES='reviews/ROUND2_DISPOSITION.md reviews/ROUND1_DISPOSITION.md README.md REPRODUCIBILITY.md AUTHOR_REPORT.md OUTLINE.md LITERATURE.md LITERATURE_VERIFICATION.json references.bib requirements.txt common.py manuscript.tex appendices.tex manuscript.pdf numbers.tex NUMBER_PROVENANCE.json number_selection.json SOURCE_MANIFEST.json SOURCE_SELECTION.json PARAMETER_LEDGER.json NOTATION.json OBSERVATIONAL_INPUTS.json EQUATIONS.json CLAIM_EVIDENCE.json CLAIM_EVIDENCE.md OUTPUT_HASHES.json snapshot_baseline.py build_metadata.py prepare_numbers.py equation_catalog.py build_tables.py build_claims.py render_figures.py build_paper.py reproduce.py capture_verification.py record_visual_review.py render_review.py validate_package.py pack_release.py standalone_check.py finalize_report.py scripts/s11c_guarded_run.py'.split()
CALC='pv_density.py pv_density.wl README.md prepare_inputs.py derived_numbers.json verification_inputs.json run_verification.py compare_engines.py verify_sympy.py verify_wolfram.wl verify_geometry_sympy.py verify_geometry_wolfram.wl verify_quadrature_sympy.py verify_quadrature_wolfram.wl verify_supplement_sympy.py verify_supplement_wolfram.wl'.split()
def payload(root):
 files=[root/f for f in ROOT_FILES]+[root/'calculations'/f for f in CALC]+[root/'evidence'/r['path'] for r in read(root/'SOURCE_MANIFEST.json')['files']]
 for folder,pattern in [('calculations/results','*.json'),('figures','*.pdf'),('figures','*.json'),('tables','*.tex')]:files+=list((root/folder).glob(pattern))
 files +=[root/f for f in ['validation/VALIDATION.json','validation/VISUAL_REVIEW.json','validation/ENVIRONMENT.json','build/BUILD_RESULT.json','build/manuscript.log','build/pdfinfo.txt','build/manuscript-extracted.txt']]
 for f in files:
  if not f.is_file() or f.is_symlink():raise RuntimeError('Missing or linked payload: '+str(f))
 return sorted(set(files),key=lambda f:str(f.relative_to(root)))
def main():
 root,out=cli();guarded();out.mkdir(parents=True,exist_ok=True)
 assert not read(root/'validation/VALIDATION.json')['failures']
 visual=read(root/'validation/VISUAL_REVIEW.json');assert visual['pdf_sha256']==sha(root/'manuscript.pdf')
 files=payload(root);manifest={'baseline':BASE,'scope':'Allowlisted standalone payload. Historical producers are inert evidence. Scratch, transcripts and archive self-certification are excluded.','files':[{'path':str(f.relative_to(root)),'sha256':sha(f),'bytes':f.stat().st_size} for f in files]};blob=(json.dumps(manifest,indent=2)+'\n').encode();(out/'PAYLOAD_MANIFEST.json').write_bytes(blob);target=out/'paper4-185ad1a7.zip'
 with zipfile.ZipFile(target,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=9) as z:
  for name,data in [(str(f.relative_to(root)),f.read_bytes()) for f in files]+[('PAYLOAD_MANIFEST.json',blob)]:
   i=zipfile.ZipInfo(name,date_time=(2026,12,2,0,0,0));i.compress_type=zipfile.ZIP_DEFLATED;i.external_attr=(0o100444 if name.startswith('evidence/') or name in ['SOURCE_MANIFEST.json','SOURCE_SELECTION.json'] else 0o100644)<<16;z.writestr(i,data)
 write(out/'RELEASE.json',{'archive':target.name,'sha256':sha(target),'bytes':target.stat().st_size,'payload_files':len(files),'baseline':BASE});print(json.dumps({'archive':target.name,'sha256':sha(target)}))
if __name__=='__main__':main()
