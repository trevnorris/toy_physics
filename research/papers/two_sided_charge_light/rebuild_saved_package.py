#!/usr/bin/env python3
"""Saved-output reproduction pipeline; invoke under the paper's shared guard.

Only an explicit reduction whitelist can execute. Neither frozen nor new physics
solvers, symbolic engines, nor the analytic Love-mode root calculation run here.
"""
import argparse
import json
import subprocess
import sys
from pathlib import Path

sys.dont_write_bytecode = True
from pack_release import load_option_manifest, local_file, relative_file, TABLE_FILES

# This whitelist is deliberately independent of the declarative manifest. A
# mislabeled manifest entry cannot turn a source-only solver into a build step.
REDUCTION_INVOCATIONS = {
    ('calculations/option_b/em/summarize_em.py',
     'calculations/option_b/em/summary_config.json',
     'calculations/option_b/em/summary_results.json'): (),
    ('calculations/option_b/optics/summarize_optics.py',
     'calculations/option_b/optics/summary_config.json',
     'calculations/option_b/optics/summary_results.json'): ('--require-complete',),
    ('calculations/option_b/frozen_diagnostics.py',
     'calculations/option_b/frozen_diagnostics_config.json',
     'calculations/option_b/frozen_diagnostics_results.json'): (),
    ('calculations/option_b/pass4/optics/reduce_modal_profiles.py',
     'calculations/option_b/pass4/optics/results/modal_uniform_results.json',
     'calculations/option_b/pass4/optics/results/modal_profile_summary.json'): (),
    ('calculations/option_b/pass4/optics/summarize_pass4_optics.py',
     'calculations/option_b/pass4/optics/configs/summary.json',
     'calculations/option_b/pass4/optics/results/summary_results.json'): (),
    ('calculations/option_b/pass4/optics/reduce_modal_profiles.py',
     'calculations/option_b/pass4/optics/results/binary_modal_results.json',
     'calculations/option_b/pass4/optics/results/binary_profile_summary.json'): (),
}


def reduction_commands(root):
    supplement = load_option_manifest(root)
    records = supplement['reproduction'].get('saved_data_only',[])
    triples=[tuple(x.get(k) for k in ('script','input','output')) for x in records]
    if set(triples) != set(REDUCTION_INVOCATIONS) or len(triples) != len(REDUCTION_INVOCATIONS):
        raise ValueError('Saved-data reduction inventory differs from the exact script/input/output whitelist')
    inventory = {x['path'] for x in supplement['files']}
    if {x[0] for x in REDUCTION_INVOCATIONS} & set(supplement['reproduction'].get('never_execute',[])):
        raise ValueError('A stored-data reducer is also marked provenance-only')
    commands = [[sys.executable,'calculations/b1_saved_data.py','--input','calculations/b1_config.json',
                 '--output','calculations/b1_results.json']]
    for entry in records:
        script = relative_file(entry['script'])
        incoming = relative_file(entry['input'])
        outgoing = relative_file(entry['output'])
        if any(p not in inventory for p in [script,incoming,outgoing]):
            raise ValueError('Reduction source/config/output absent from supplement inventory')
        for p in [script,incoming,outgoing]:
            local_file(root,p)
        supplied_flags = tuple(entry.get('arguments',[]))
        allowed_flags = REDUCTION_INVOCATIONS[(script,incoming,outgoing)]
        if supplied_flags not in [(),allowed_flags]:
            raise ValueError('Unrecognized reduction flags: '+script)
        commands.append([sys.executable,script,'--input',incoming,'--output',outgoing,*allowed_flags])
    return commands


def deterministic_outputs(root):
    supplement = load_option_manifest(root)
    paths = set(TABLE_FILES) | {'calculations/b1_results.json','NUMBER_PROVENANCE.json','numbers.tex',
             'figures/FIGURE_DATA.json','figures/FIGURE_MANIFEST.json',
             'figures/OPTION_B_FIGURE_DATA.json','figures/OPTION_B_FIGURE_MANIFEST.json'}
    for entry in supplement['reproduction']['saved_data_only']:
        paths.add(relative_file(entry['output']))
        paths.update(relative_file(p) for p in entry.get('deterministic_outputs',[]))
    figures = json.loads((root/'figures/FIGURE_MANIFEST.json').read_text())
    paths.update('figures/'+f['path'] for f in figures['outputs'])
    for name in paths:
        local_file(root,name)
    return sorted(paths)


def presentation_commands(root, validation_output='validation', rebuild_declarations=False):
    commands = reduction_commands(root)
    if rebuild_declarations:
        commands += [
            [sys.executable,'build_option_b_manifest.py','--input','.','--output','OPTION_B_MANIFEST.json'],
            [sys.executable,'make_number_selection.py','--input','.','--output','number_selection.json'],
            [sys.executable,'assemble_provenance.py','--input','.','--output','.']]
    commands += [
        [sys.executable,'render_tables.py','--input','.','--output','tables'],
        [sys.executable,'render_figures.py','--input','.','--output','figures'],
        [sys.executable,'prepare_numbers.py','--input','number_selection.json',
         '--output','NUMBER_PROVENANCE.json','--tex-output','numbers.tex'],
        ['bash','build.sh'],
        [sys.executable,'validate_package.py','--input','.','--output',str(validation_output)]]
    return commands


def execute_commands(root, commands, log_directory, prefix='pipeline'):
    log_directory.mkdir(parents=True,exist_ok=True)
    for i,command in enumerate(commands,1):
        with (log_directory/f'{prefix}-{i}.log').open('w') as log:
            subprocess.run(command,cwd=root,stdout=log,stderr=subprocess.STDOUT,check=True)


def main():
    p=argparse.ArgumentParser()
    p.add_argument('--input',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--standalone-output',type=Path,required=True)
    args=p.parse_args()
    root=args.input.resolve();out=args.output.resolve();standalone=args.standalone_output.resolve()
    out.relative_to(root);standalone.relative_to(root)
    execute_commands(root,[[sys.executable,'build_option_b_manifest.py','--input','.','--output','OPTION_B_MANIFEST.json']],root/'_scratch/presentation-rebuild','inventory')
    commands=presentation_commands(root,out,rebuild_declarations=True)
    commands.append([sys.executable,'standalone_check.py','--input','.', '--output',str(standalone)])
    execute_commands(root,commands,root/'_scratch/presentation-rebuild')
    print('Stored-output reductions, figures, number export, typesetting, validation and standalone reproduction complete; no physics/CAS/Love-root replay.',flush=True)

if __name__=='__main__':
    main()
