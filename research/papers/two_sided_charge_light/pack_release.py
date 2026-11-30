#!/usr/bin/env python3
"""Create a deterministic, explicit-allowlist standalone archive; no Git/network."""
import argparse,hashlib,json,zipfile
from pathlib import Path

ROOT_FILES='manuscript.tex manuscript.pdf references.bib numbers.tex README.md REPRODUCIBILITY.md REVIEW_STATUS.md AUTHOR_REPORT.md AUTHOR_DECISIONS.md LITERATURE.md CLAIM_EVIDENCE.md CLAIM_EVIDENCE.json NUMBER_PROVENANCE.json SOURCE_MANIFEST.json SOURCE_SELECTION.json number_selection.json static_number_notes.json requirements.txt build.sh render_figures.py prepare_numbers.py make_number_selection.py assemble_provenance.py validate_package.py standalone_check.py rebuild_saved_package.py pack_release.py check_release.py snapshot_baseline.py'.split()
CALC_FILES='README.md b1_config.json b1_saved_data.py b1_results.json verification_config.json verify_sympy.py verify_wolfram.wl run_verification.py sympy_results.json wolfram_results.json verification_summary.json'.split()
VALIDATION_FILES='validation_status.json validation_results.json SOURCE_HASH_VALIDATION.json PROVENANCE_LINKS.json VISUAL_INSPECTION.md PASS2_AUDIT.md STANDALONE_RESULT.json'.split()
def sha(b):return hashlib.sha256(b).hexdigest()
def files(root):
    names=list(ROOT_FILES)
    names+=['evidence/'+f['path'] for f in json.loads((root/'SOURCE_MANIFEST.json').read_text())['files']]
    names+=['calculations/'+n for n in CALC_FILES]
    names+=['validation/'+n for n in VALIDATION_FILES]
    names+=['scripts/s11c_guarded_run.py']
    names+=['figures/'+f['path'] for f in json.loads((root/'figures/FIGURE_MANIFEST.json').read_text())['outputs']]
    names+=['figures/FIGURE_DATA.json','figures/FIGURE_MANIFEST.json']
    if len(names)!=len(set(names)):raise ValueError('duplicate allowlist entry')
    for n in sorted(names):
        p=root/n
        if p.is_symlink() or not p.is_file():raise ValueError('missing/linked release file: '+n)
        p.resolve().relative_to(root)
        yield n,p.read_bytes()
def main():
    p=argparse.ArgumentParser();p.add_argument('--input',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();root=a.input.resolve();out=a.output.resolve();out.relative_to(root);out.parent.mkdir(parents=True,exist_ok=True)
    content=dict(files(root));manifest={'baseline_commit':'3b9e18415017f3dcdee0f21771ab17ce8290fef8','purpose':'Unpublished author-inspection package; no license or publication status assigned','scope':'Explicit file allowlist; excludes runtime logs, caches, build intermediates, literature scans and other checkout files','files':[{'path':n,'bytes':len(b),'sha256':sha(b)} for n,b in content.items()]}
    content['RELEASE_MANIFEST.json']=(json.dumps(manifest,indent=2)+'\n').encode()
    content['SHA256SUMS']=(''.join(sha(b)+'  '+n+'\n' for n,b in sorted(content.items()))).encode()
    with zipfile.ZipFile(out,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=9) as z:
        for n,b in sorted(content.items()):
            info=zipfile.ZipInfo(n,date_time=(2026,11,30,0,0,0));info.compress_type=zipfile.ZIP_DEFLATED;info.create_system=3;info.external_attr=(0o100644<<16);z.writestr(info,b)
    (out.parent/'RELEASE_MANIFEST.json').write_bytes(content['RELEASE_MANIFEST.json'])
    result={'archive':out.name,'bytes':out.stat().st_size,'sha256':sha(out.read_bytes()),'payload_files':len(manifest['files']),'runtime_files_included':False}
    (out.parent/'ARCHIVE_RESULT.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result),flush=True)
if __name__=='__main__':main()
