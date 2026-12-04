#!/usr/bin/env python3
"""Explicit allowlist, fixed metadata, no field chunks or process transcripts."""
from common import *
import zipfile
ROOT_FILES='README.md REPRODUCIBILITY.md AUTHOR_REPORT.md OUTLINE.md LITERATURE.md LITERATURE_VERIFICATION.json references.bib requirements.txt common.py manuscript.tex appendices.tex manuscript.pdf numbers.tex NUMBER_PROVENANCE.json SOURCE_MANIFEST.json SOURCE_SELECTION.json PARAMETER_LEDGER.json NOTATION.json OBSERVATIONAL_INPUTS.json EQUATIONS.json CLAIM_EVIDENCE.json CLAIM_EVIDENCE.md OUTPUT_HASHES.json VISUAL_REVIEW.json snapshot_baseline.py build_metadata.py prepare_numbers.py equation_catalog.py build_claims.py render_figures.py build_paper.py reproduce.py capture_verification.py render_review.py record_visual_review.py validate_package.py verify_baseline.py pack_release.py standalone_check.py finalize_report.py scripts/s11c_guarded_run.py reviews/ROUND1_VERBATIM.md reviews/ROUND1_DISPOSITION.md'.split()
CALC_FILES='README.md verification_inputs.json run_verification.py compare_engines.py wolfram_diagnostics.py verify_foundations_sympy.py verify_foundations_wolfram.wl verify_geometry_sympy.py verify_geometry_wolfram.wl verify_optics_sympy.py verify_optics_wolfram.wl verify_quadrature_sympy.py verify_quadrature_wolfram.wl verify_saved_sympy.py verify_saved_wolfram.wl verify_gravity_sympy.py verify_gravity_wolfram.wl'.split()
ROOT_FILES += ['reviews/ROUND2_VERBATIM.md','reviews/ROUND2_DISPOSITION.md']
def payload(root,include_hashes=True):
 names=ROOT_FILES if include_hashes else [n for n in ROOT_FILES if n!='OUTPUT_HASHES.json'];files=[root/n for n in names]+[root/'calculations'/n for n in CALC_FILES]
 files += [root/'evidence'/r['path'] for r in read(root/'SOURCE_MANIFEST.json')['files']]
 for folder,pattern in [('calculations/results','*.json'),('figures','*.pdf'),('figures','*.json')]:files+=list((root/folder).glob(pattern))
 files += [root/n for n in ['validation/VALIDATION.json','validation/BASELINE_PRESERVATION.json','validation/ENVIRONMENT.json','build/BUILD_RESULT.json','build/manuscript.log','build/pdfinfo.txt','build/manuscript-extracted.txt']]
 for p in files:
  if not p.is_file() or p.is_symlink():raise RuntimeError('Missing or linked payload: '+str(p))
  if '/fields/' in str(p) and p.name.endswith('.json.gz'):raise RuntimeError('Forbidden annex chunk')
 return sorted(set(files),key=lambda p:p.relative_to(root).as_posix())
def main():
 root,out=cli();guarded();out.mkdir(parents=True,exist_ok=True)
 if read(root/'validation/VALIDATION.json')['failures']:raise RuntimeError('Validation failed')
 files=payload(root);man={'baseline':BASE,'scope':'Standalone saved-data publication and new analytic verification; no historical simulation producers or annex chunks.','files':[{'path':p.relative_to(root).as_posix(),'sha256':sha(p),'bytes':p.stat().st_size} for p in files]};blob=(json.dumps(man,indent=2)+'\n').encode();(out/'PAYLOAD_MANIFEST.json').write_bytes(blob);target=out/'paper5-bd6919ee.zip'
 with zipfile.ZipFile(target,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=9) as z:
  for name,data in [(p.relative_to(root).as_posix(),p.read_bytes()) for p in files]+[('PAYLOAD_MANIFEST.json',blob)]:
   info=zipfile.ZipInfo(name,date_time=(2026,12,3,0,0,0));info.compress_type=zipfile.ZIP_DEFLATED;info.external_attr=(0o100444 if name.startswith('evidence/') or name in ['SOURCE_MANIFEST.json','SOURCE_SELECTION.json'] else 0o100644)<<16;z.writestr(info,data)
 write(out/'RELEASE.json',{'baseline':BASE,'archive':target.name,'sha256':sha(target),'bytes':target.stat().st_size,'payload_files':len(files),'standalone_result':'STANDALONE_RESULT.json','no_push':True,'no_simulation_replay':True})
if __name__=='__main__':main()
