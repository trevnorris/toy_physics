#!/usr/bin/env python3
"""Bookkeeping queue for the 46 as-yet uncomputed R2 time-domain cases."""
import concurrent.futures
import json
from pathlib import Path
import subprocess
import sys
import threading


def main():
    root = Path(__file__).resolve().parents[3]
    t = 'software/stage1_solver/tools/path_a_stage1_a1_'
    d = 'research/pde_ledger_v3/_measurements/path_a_stage1_a1_data/'
    scratch = root / '_scratch/path_a_stage1_a1/retarded_remaining_batch'
    scratch.mkdir(exist_ok=False)
    axis = json.loads((root / (d + 'euclidean_analytic.json')).read_text())
    names = [k[len('R1_'):-len('_axis')] for k in axis if k.startswith('R1_') and k.endswith('_axis')]
    tasks = []
    for reg in ['R2a', 'R2b2', 'R2b3']:
        for i, pop in enumerate(names):
            if (reg, i) in [('R2a', 0), ('R2b2', 10)]:
                continue
            name = f'retarded_complete_{reg.lower()}_pop{i:02d}'
            catalog = d + f'r2_complete_catalogs/{reg.lower()}_pop{i:02d}.json'
            cmd = [sys.executable, t + 'run_resumed.py', '--name', name, '--memory-gib', '4']
            inputs = [__file__, catalog, d + 'r2_outer.json', d + 'exterior_extended.json']
            inputs += [t + s + '.py' for s in ['r2_retarded_complete', 'r2_time_evaluator', 'r2_fast_response', 'r2_response', 'metric_kernel', 'r2_boundary']]
            for path in inputs:
                cmd += ['--input', str(Path(path).relative_to(root) if Path(path).is_absolute() else path)]
            cmd += ['--', sys.executable, t + 'r2_retarded_complete.py', '--regulator', reg, '--population', pop,
                    '--catalog', catalog, '--outer', d + 'r2_outer.json', '--extended', d + 'exterior_extended.json',
                    '--output', d + name + '.json']
            tasks.append({'name': name, 'regulator': reg, 'population': pop, 'command': cmd})
    (scratch / 'queue.json').write_text(json.dumps(tasks, indent=2) + '\n')
    records, lock = [], threading.Lock()

    def work(task):
        with (scratch / (task['name'] + '.stdout')).open('xb') as out, (scratch / (task['name'] + '.stderr')).open('xb') as err:
            result = subprocess.run(task['command'], cwd=root, stdout=out, stderr=err)
        record = {k: v for k, v in task.items() if k != 'command'}
        record['exit_code'] = result.returncode
        with lock:
            records.append(record)
            (scratch / 'results.json').write_text(json.dumps(records, indent=2) + '\n')
        if result.returncode:
            print(json.dumps(record), flush=True)

    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        list(pool.map(work, tasks))
    print(json.dumps({'completed': len(records), 'failures': [v for v in records if v['exit_code']]}), flush=True)


if __name__ == '__main__':
    main()
