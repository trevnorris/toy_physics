#!/usr/bin/env python3
"""Create the explicit-inventory major-revision archive; no physics/CAS/Git.

The frozen baseline and new author supplement have separate manifests. Runtime
checkpoints cannot enter the archive through directory traversal or copytree.
"""
import argparse
import hashlib
import json
import zipfile
from pathlib import Path, PurePosixPath

BASELINE = '3b9e18415017f3dcdee0f21771ab17ce8290fef8'
ROOT_FILES = '''manuscript.tex appendices.tex manuscript.pdf references.bib numbers.tex
README.md REPRODUCIBILITY.md REVIEW_STATUS.md AUTHOR_REPORT.md AUTHOR_DECISIONS.md
LITERATURE.md REVISION_RESPONSE.md PASS4_RESPONSE.md PASS5_RESPONSE.md PASS6_RESPONSE.md CLAIM_EVIDENCE.md CLAIM_EVIDENCE.json
NUMBER_PROVENANCE.json SOURCE_MANIFEST.json SOURCE_SELECTION.json OPTION_B_MANIFEST.json
number_selection.json static_number_notes.json requirements.txt build.sh
render_figures.py render_option_b_figures.py render_schematics.py render_tables.py schematic_layout.json prepare_numbers.py
make_number_selection.py assemble_provenance.py build_option_b_manifest.py
validate_package.py standalone_check.py rebuild_saved_package.py pack_release.py
check_release.py snapshot_baseline.py'''.split()
CALC_FILES = '''README.md b1_config.json b1_saved_data.py b1_results.json
verification_config.json verify_sympy.py verify_wolfram.wl run_verification.py
sympy_results.json wolfram_results.json verification_summary.json'''.split()
TABLE_FILES = ['tables/'+n+'.tex' for n in
               ['maxwell_check','sharp_convergence','width_sweep','observational_targets','null_split','absorption','interface_wall','guide_tradeoff']]
VALIDATION_FILES = '''validation_status.json validation_results.json SOURCE_HASH_VALIDATION.json
PROVENANCE_LINKS.json VISUAL_INSPECTION.md PASS2_AUDIT.md MAJOR_REVISION_AUDIT.md
PASS4_AUDIT.md PASS5_AUDIT.md PASS6_AUDIT.md STANDALONE_RESULT.json'''.split()
EXCLUDED_PARTS = {'_scratch','__pycache__','mpl-cache','.git','build','literature'}


def sha(b):
    return hashlib.sha256(b).hexdigest()


def relative_file(name):
    p = PurePosixPath(name)
    if (not isinstance(name,str) or not name or p.is_absolute() or '..' in p.parts
            or '\\' in name or name.endswith('/') or p.suffix.lower() in {'.zip','.npz','.npy'}
            or any(x in EXCLUDED_PARTS for x in p.parts)):
        raise ValueError('Unsafe or runtime package path: '+str(name))
    return name


def local_file(root, name):
    relative_file(name)
    p = root/name
    if p.is_symlink() or not p.is_file():
        raise ValueError('Missing or linked package input: '+name)
    p.resolve().relative_to(root)
    return p


def load_option_manifest(root, verify=True):
    manifest = json.loads((root/'OPTION_B_MANIFEST.json').read_text())
    if manifest.get('schema') != 'paper2-option-b-manifest-v1':
        raise ValueError('Unsupported Option B manifest schema')
    if manifest.get('baseline_commit') != BASELINE:
        raise ValueError('Option B baseline differs from fixed evidence')
    if any(k not in manifest for k in ['files','missing_files','incomplete_controls','reproduction']):
        raise ValueError('Incomplete Option B inventory structure')
    if manifest['missing_files'] or manifest['incomplete_controls'] or manifest.get('unmatched_recorded_hashes'):
        raise ValueError('Supplement has missing files, unfinished controls or unmatched producing hashes')
    if manifest.get('pending_author_controls'):
        raise ValueError('Required supplement author choice remains pending')
    if not all(c.get('status')=='completed' for c in manifest.get('controls',[])):
        raise ValueError('Supplement contains an unfinished numerical control')
    if manifest.get('symbolic_layers') != [{'control':'paired-CAS','declared_checks':116},{'control':'P4-paired-CAS','declared_checks':40},{'control':'P5-paired-CAS','declared_checks':27},{'control':'P6-paired-CAS','declared_checks':31}]:
        raise ValueError('The 116, 40, 27 and 31 symbolic checks must remain separate layers')
    seen = set()
    for entry in manifest['files']:
        name = relative_file(entry['path'])
        if name in seen:
            raise ValueError('Duplicate Option B inventory path: '+name)
        seen.add(name)
        if verify:
            raw = local_file(root,name).read_bytes()
            if sha(raw) != entry['sha256'] or len(raw) != entry['bytes']:
                raise ValueError('Option B input hash/size differs: '+name)
    return manifest


def payload_paths(root):
    root = root.resolve()
    names = set(ROOT_FILES+TABLE_FILES)
    frozen = json.loads((root/'SOURCE_MANIFEST.json').read_text())
    for entry in frozen['files']:
        name = 'evidence/'+entry['path']
        raw = local_file(root,name).read_bytes()
        if sha(raw) != entry['sha256']:
            raise ValueError('Frozen evidence changed: '+name)
        names.add(name)
    if len(frozen['files']) != 172:
        raise ValueError('Frozen evidence inventory changed')
    supplement = load_option_manifest(root)
    names.update(f['path'] for f in supplement['files'])
    names.update('calculations/'+n for n in CALC_FILES)
    names.update('validation/'+n for n in VALIDATION_FILES)
    names.update(['scripts/s11c_guarded_run.py','reviews/CLAUDE_MAJOR_REVISION.md','reviews/CLAUDE_ROUND2.md',
                  'figures/FIGURE_DATA.json','figures/FIGURE_MANIFEST.json',
                  'figures/OPTION_B_FIGURE_DATA.json','figures/OPTION_B_FIGURE_MANIFEST.json'])
    figure_manifest = json.loads((root/'figures/FIGURE_MANIFEST.json').read_text())
    names.update('figures/'+f['path'] for f in figure_manifest['outputs'])
    # Dependencies referenced by the explicit supplement inventory must be
    # included, not silently borrowed from the changing research checkout.
    for entry in supplement['files']:
        for key in ['producing_sources','configurations','input_paths']:
            for dependency in entry.get(key,[]):
                relative_file(dependency)
                if dependency not in names:
                    raise ValueError('Supplement dependency absent from package: '+dependency)
    for name in sorted(names):
        local_file(root,name)
    return sorted(names)


def files(root):
    for name in payload_paths(root):
        yield name, (root/name).read_bytes()


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--input',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True)
    args = p.parse_args()
    root, out = args.input.resolve(), args.output.resolve()
    out.relative_to(root)
    if out.name in {'paper2-pass2.zip','paper2-major-revision.zip','paper2-pass4.zip','paper2-pass5.zip'}:
        raise ValueError('Preserve prior candidates; use paper2-pass6.zip for this revision')
    out.parent.mkdir(parents=True,exist_ok=True)
    content = dict(files(root))
    manifest = {
        'baseline_commit':BASELINE,
        'purpose':'Unpublished Pass 6 referee-inspection package; no license or publication status assigned',
        'supplement_status':'Author-written post-baseline supplement controls; not yet independently reviewed',
        'scope':'Explicit inventory; excludes runtime logs/checkpoints, caches, build products, literature scans and other checkout files',
        'symbolic_layers':[{'control':'paired-CAS','checks':116},{'control':'P4-paired-CAS','checks':40},{'control':'P5-paired-CAS','checks':27},{'control':'P6-paired-CAS','checks':31}],
        'author_dispositions':load_option_manifest(root).get('author_dispositions',[]),
        'files':[{'path':n,'bytes':len(b),'sha256':sha(b)} for n,b in content.items()]}
    content['RELEASE_MANIFEST.json'] = (json.dumps(manifest,indent=2)+'\n').encode()
    content['SHA256SUMS'] = ''.join(sha(b)+'  '+n+'\n' for n,b in sorted(content.items())).encode()
    with zipfile.ZipFile(out,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=9) as archive:
        for name,raw in sorted(content.items()):
            info=zipfile.ZipInfo(name,date_time=(2026,11,30,0,0,0))
            info.compress_type=zipfile.ZIP_DEFLATED
            info.create_system=3
            info.external_attr=(0o100644<<16)
            archive.writestr(info,raw)
    out.with_suffix('.manifest.json').write_bytes(content['RELEASE_MANIFEST.json'])
    result={'archive':out.name,'bytes':out.stat().st_size,'sha256':sha(out.read_bytes()),
            'payload_files':len(manifest['files']),'runtime_files_included':False,
            'supplement_manifest_sha256':sha((root/'OPTION_B_MANIFEST.json').read_bytes())}
    out.with_suffix('.archive.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result),flush=True)

if __name__ == '__main__':
    main()
