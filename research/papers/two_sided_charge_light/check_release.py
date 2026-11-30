#!/usr/bin/env python3
"""Verify/extract a release and rebuild from its own bytes. Run under guard.

No network, Git, archived solver, trajectory interpolation, or Wolfram launch.
The serialized author CAS results and their source hashes are checked locally.
"""
import argparse,hashlib,json,subprocess,sys,zipfile
from pathlib import Path,PurePosixPath
def sha(b):return hashlib.sha256(b).hexdigest()
def main():
    p=argparse.ArgumentParser();p.add_argument('--input',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();out=a.output.resolve();out.mkdir(parents=True,exist_ok=False);root=out/'package';root.mkdir()
    with zipfile.ZipFile(a.input) as z:
        names=z.namelist()
        if len(names)!=len(set(names)):raise ValueError('duplicate archive entry')
        for info in z.infolist():
            n=info.filename;parts=PurePosixPath(n).parts
            if n.startswith('/') or '..' in parts or '\\' in n or (info.external_attr>>16)&0o170000!=0o100000:raise ValueError('unsafe archive member: '+n)
            if any(x in parts for x in ['_scratch','__pycache__','mpl-cache','.git','build','literature']):raise ValueError('unclean archive member: '+n)
        manifest=json.loads(z.read('RELEASE_MANIFEST.json'));expected={f['path'] for f in manifest['files']}|{'RELEASE_MANIFEST.json','SHA256SUMS'}
        if set(names)!=expected:raise ValueError('archive manifest inventory mismatch')
        for f in manifest['files']:
            b=z.read(f['path'])
            if len(b)!=f['bytes'] or sha(b)!=f['sha256']:raise ValueError('archive payload hash mismatch: '+f['path'])
        sums=z.read('SHA256SUMS').decode().splitlines()
        if set(s.split('  ',1)[1] for s in sums)!=set(names)-{'SHA256SUMS'}:raise ValueError('checksum inventory mismatch')
        for line in sums:
            h,n=line.split('  ',1)
            if sha(z.read(n))!=h:raise ValueError('checksum mismatch: '+n)
        for n in names:
            dest=root/n;dest.parent.mkdir(parents=True,exist_ok=True);dest.write_bytes(z.read(n))
    before={n:sha((root/n).read_bytes()) for n in ['calculations/b1_results.json','NUMBER_PROVENANCE.json','numbers.tex']}
    figures=json.loads((root/'figures/FIGURE_MANIFEST.json').read_text())
    before.update({'figures/'+f['path']:f['sha256'] for f in figures['outputs']})
    commands=[[sys.executable,'calculations/b1_saved_data.py','--input','calculations/b1_config.json','--output','calculations/b1_results.json'],[sys.executable,'render_figures.py','--input','.','--output','figures'],[sys.executable,'prepare_numbers.py','--input','number_selection.json','--output','NUMBER_PROVENANCE.json','--tex-output','numbers.tex'],['bash','build.sh'],[sys.executable,'validate_package.py','--input','.','--output','validation']]
    for i,cmd in enumerate(commands):
        with (out/f'rebuild-{i+1}.log').open('w') as log:subprocess.run(cmd,cwd=root,stdout=log,stderr=subprocess.STDOUT,check=True)
    matches={n:sha((root/n).read_bytes())==h for n,h in before.items()}
    result={'archive_sha256':sha(a.input.read_bytes()),'payload_files':len(manifest['files']),'safe_members_and_hashes':True,'reproduced':matches,'mechanical_validation':json.loads((root/'validation/validation_status.json').read_text()),'commands':commands,'network_required':False,'git_required':False,'archived_physics_executed':False,'CAS_replayed':False,'note':'CAS source/input hashes and paired residuals validated; licensed symbolic rerun is a separate explicit command. PDF timestamps may differ.'}
    (out/'RELEASE_CHECK_RESULT.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result),flush=True)
    if not all(matches.values()):raise RuntimeError('saved-data archive reproduction differs; see raw comparisons')
if __name__=='__main__':main()
