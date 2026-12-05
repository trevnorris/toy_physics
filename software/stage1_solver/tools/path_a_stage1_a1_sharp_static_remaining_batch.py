"""Run only the five uncomputed, sign-certified sharp static preparations."""
import json
from pathlib import Path
import subprocess
import sys


def main():
    root = Path(__file__).resolve().parents[3]
    t = 'software/stage1_solver/tools/path_a_stage1_a1_'
    d = 'research/pde_ledger_v3/_measurements/path_a_stage1_a1_data/'
    scratch = root/'_scratch/path_a_stage1_a1/sharp_static_remaining_batch'
    scratch.mkdir(exist_ok=False)
    signs = json.loads((root/(d+'euclidean_barriers_sympy_corrected.json')).read_text())
    tasks = [(4, 'Pop-Sxi_xi-1over2_m0'), (1, 'Pop-S0_m0.01'),
             (2, 'Pop-S0_m0.1'), (3, 'Pop-S0_m0.5'), (5, 'Pop-Sxi_xi-1over2_m0.1')]
    queue = []
    for index, population in tasks:
        evidence = {ch: signs[population+'_zero_mode_'+ch+'_sign'] for ch in ['FW', 'FR']}
        if not all(row['uniform_sign_certificate'] for row in evidence.values()):
            raise RuntimeError('No global no-zero certificate for this preparation.')
        name = f'sharp_static_pop{index:02d}'
        command = [sys.executable, t+'run_resumed.py', '--name', name, '--memory-gib', '4']
        for path in [t+s+'.py' for s in ['sharp_static_remaining_batch', 'sharp_static', 'sharp_euclidean', 'metric_kernel', 'r2_boundary']]+[d+'euclidean_barriers_sympy_corrected.json', d+'euclidean_barriers_wolfram_corrected.json']:
            command += ['--input', path]
        command += ['--', sys.executable, t+'sharp_static.py', '--population', population, '--output', d+name+'.json']
        queue.append({'name': name, 'population': population, 'domain_evidence': evidence, 'command': command})
    (scratch/'queue.json').write_text(json.dumps(queue, indent=2)+'\n')
    results = []
    for row in queue:
        with (scratch/(row['name']+'.stdout')).open('xb') as stdout, (scratch/(row['name']+'.stderr')).open('xb') as stderr:
            rc = subprocess.call(row['command'], cwd=root, stdout=stdout, stderr=stderr)
        result = {'name': row['name'], 'exit_code': rc}
        results.append(result)
        (scratch/'results.json').write_text(json.dumps(results, indent=2)+'\n')
        if rc: print(json.dumps(result), flush=True)
    print(json.dumps({'completed': len(results), 'results': results}), flush=True)


if __name__ == '__main__': main()
