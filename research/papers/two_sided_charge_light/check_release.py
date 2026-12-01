#!/usr/bin/env python3
"""Check and rebuild a standalone major-revision archive under the shared guard.

No network/Git, physics solver, CAS engine or Love-mode root solve is launched.
The explicit whitelist permits stored-output reductions and presentation only.
"""
import argparse
import hashlib
import json
import stat
import sys
import zipfile
from pathlib import Path, PurePosixPath

sys.dont_write_bytecode=True
from pack_release import payload_paths, relative_file
from rebuild_saved_package import deterministic_outputs, presentation_commands, execute_commands


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def main():
    p=argparse.ArgumentParser();p.add_argument('--input',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    args=p.parse_args();out=args.output.resolve();out.mkdir(parents=True,exist_ok=False);root=out/'package';root.mkdir()
    with zipfile.ZipFile(args.input) as archive:
        names=archive.namelist()
        if len(names)!=len(set(names)):
            raise ValueError('Duplicate archive entry')
        for info in archive.infolist():
            name=info.filename
            if name not in ['RELEASE_MANIFEST.json','SHA256SUMS']:
                relative_file(name)
            parts=PurePosixPath(name).parts
            if (name.startswith('/') or '..' in parts or '\\' in name
                    or stat.S_IFMT(info.external_attr>>16)!=stat.S_IFREG):
                raise ValueError('Unsafe archive member: '+name)
        manifest=json.loads(archive.read('RELEASE_MANIFEST.json'))
        expected={f['path'] for f in manifest['files']}|{'RELEASE_MANIFEST.json','SHA256SUMS'}
        if set(names)!=expected or len(manifest['files'])!=len(expected)-2:
            raise ValueError('Archive manifest inventory mismatch')
        for entry in manifest['files']:
            raw=archive.read(entry['path'])
            if len(raw)!=entry['bytes'] or sha(raw)!=entry['sha256']:
                raise ValueError('Archive payload hash mismatch: '+entry['path'])
        sums=archive.read('SHA256SUMS').decode().splitlines()
        named_sums=[line.split('  ',1)[1] for line in sums]
        if len(named_sums)!=len(set(named_sums)) or set(named_sums)!=set(names)-{'SHA256SUMS'}:
            raise ValueError('Checksum inventory mismatch')
        for line in sums:
            digest,name=line.split('  ',1)
            if sha(archive.read(name))!=digest:
                raise ValueError('Checksum mismatch: '+name)
        for name in names:
            dest=root/name;dest.parent.mkdir(parents=True,exist_ok=True);dest.write_bytes(archive.read(name))
    # This also verifies the fixed snapshot and complete supplementary manifest,
    # independently of the ZIP's outer checksum inventory.
    payload=payload_paths(root)
    if set(payload)!={f['path'] for f in manifest['files']}:
        raise ValueError('Archive contents differ from its explicit source inventory')
    before={name:sha((root/name).read_bytes()) for name in deterministic_outputs(root)}
    commands=presentation_commands(root)
    execute_commands(root,commands,out,'rebuild')
    matches={name:sha((root/name).read_bytes())==digest for name,digest in before.items()}
    result={
        'archive_sha256':sha(args.input.read_bytes()),'payload_files':len(manifest['files']),
        'safe_members_and_hashes':True,'reproduced':matches,
        'mechanical_validation':json.loads((root/'validation/validation_status.json').read_text()),
        'commands':commands,'network_required':False,'git_required':False,
        'archived_physics_executed':False,'post_baseline_physics_executed':False,
        'CAS_replayed':False,'Love_root_replayed':False,
        'Pass5_eigenproblem_replayed':False,'Pass5_CAS_replayed':False,'Pass4_eigenproblem_replayed':False,'Pass4_continuum_quadrature_replayed':False,
        'symbolic_layers_preserved':[116,40,27,31],
        'note':'Archived and post-baseline source/input hashes are checked; only six independently whitelisted script/input/output reductions (five reducer scripts), baseline B1 reduction, rendering, number export, typesetting and validation run. These checks are not independent scientific review. PDF timestamps may differ.'}
    (out/'RELEASE_CHECK_RESULT.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result),flush=True)
    if not all(matches.values()):
        raise RuntimeError('Stored-output archive reproduction differs; raw comparisons emitted')

if __name__=='__main__':
    main()
