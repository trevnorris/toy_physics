#!/usr/bin/env python3
"""Reproduce in a fresh explicit-inventory copy, under an enclosing shared guard.

The copy excludes live checkpoints and archived runtime logs. Physics and CAS
sources are packaged as provenance, never executed by this checker.
"""
import argparse
import hashlib
import json
import shutil
import sys
from pathlib import Path

sys.dont_write_bytecode=True
from pack_release import payload_paths
from rebuild_saved_package import deterministic_outputs, presentation_commands, execute_commands


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    p=argparse.ArgumentParser();p.add_argument('--input',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    args=p.parse_args();src=args.input.resolve();dst=args.output.resolve();dst.relative_to(src)
    paths=payload_paths(src)
    expected={name:sha(src/name) for name in deterministic_outputs(src)}
    dst.mkdir(parents=True,exist_ok=False)
    for name in paths:
        dest=dst/name;dest.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(src/name,dest)
    commands=presentation_commands(dst)
    execute_commands(dst,commands,dst/'_scratch/reproduction','command')
    comparisons={name:sha(dst/name)==digest for name,digest in expected.items()}
    result={
        'copied_input':str(src),'copy':str(dst),'copied_files':len(paths),'commands':commands,
        'same_saved_data_outputs':comparisons,
        'mechanical_validation':json.loads((dst/'validation/validation_status.json').read_text()),
        'git_required':False,'network_required':False,'archived_solver_executed':False,
        'post_baseline_solver_executed':False,'CAS_replayed':False,'Love_root_replayed':False,
        'Pass5_eigenproblem_replayed':False,'Pass5_CAS_replayed':False,'Pass4_eigenproblem_replayed':False,'Pass4_continuum_quadrature_replayed':False,
        'symbolic_layers_preserved':[116,40,27,31],
        'note':'Only six independently whitelisted script/input/output reductions (five reducer scripts), baseline B1 reduction and presentation tools run. Physics/CAS/modal/root source and input hashes are archival provenance. PDF timestamps may differ. These checks are not independent scientific review.'}
    (dst/'STANDALONE_RESULT.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result),flush=True)
    if not all(comparisons.values()):
        raise RuntimeError('Stored-output reproduction differs; raw comparisons emitted')

if __name__=='__main__':
    main()
