"""Arbitrary-precision causal CQ at the largest saved independent discrepancies.

No Bromwich integral is replayed. Cauchy's coefficient formula is evaluated
directly at index N/2, using conjugacy and alternating real Fourier weights.
"""
import json
from pathlib import Path
import mpmath as mp
from path_a_stage1_a1_metric_kernel import populations
from path_a_stage1_a1_r2_response import Response

mp.mp.dps = 75
d = Path('research/pde_ledger_v3/_measurements/path_a_stage1_a1_data')
out = {}
def load(name): return json.loads((d/(name+'.json')).read_text())
def text(x): return mp.nstr(x, 65)
def val(x): return mp.mpc(x['real'], x['imag'])
def enc(x): return {'real': text(mp.re(x)), 'imag': text(mp.im(x))}
def emit(k, v):
    out[k] = v
    (d/'time_mp_cq.json').write_text(json.dumps(out, indent=2)+'\n')
    print(json.dumps({'key': k, 'value': v}), flush=True)

selected = {}
for row in load('response_reconciliation')['largest_time_discretization_differences']:
    selected.setdefault(row['case'], row)
emit('selection_operands', selected)
emit('scope', {'working_dps': 75, 'selection': 'Largest saved normalized full-response discrepancy in each distinct preparation present among the 20 worst samples.',
              'method': 'BDF2 causal generating series; direct Cauchy coefficient at n=N/2, horizon T=2t. All physical pole and origin subtractions match the saved calculation.',
              'new_controls': 'Arbitrary-precision kernel evaluation and summation; extraction powers 32 and 40 replace the noise-sensitive long-double 14/18 pilot at these selected points.',
              'no_replay': 'Saved independent Bromwich values are reused verbatim.',
              'error_scope': 'Grid, extraction-radius and extrapolation differences are observed controls, not interval bounds.'})
outer = load('r2_outer')
for case, sample in selected.items():
    old = load('retarded_complete_'+case)
    scope = old['scope']
    model = Response(scope['regulator'], dict(populations())[scope['population']], outer, scope['population'])
    ch = sample['channel']
    channel = ['FW', 'FR'][ch]
    ks, index = sample['sample'][len('comparison_k'):].split('_t')
    prefix = 'Bromwich_k'+ks+'_'+channel+'_t'+index+'_degree'
    keys = [key for key in old if key.startswith(prefix)]
    key = max(keys, key=lambda x: int(x.split('_degree')[-1]))
    saved = old[key]
    t = mp.mpf(saved['t_cLambda'])
    T = 2*t
    k = mp.mpf(ks)
    origin = [(int(x['order']), val(x['coefficient'])) for x in scope['origin_Laurent_terms'][ch]]
    poles = [(val(x['z_over_Lambda2']), val(x['residue_times_hLambda2']))
             for x in old['physical_catalog_'+channel]['root_records']]
    emit(case+'_saved_operands', {'sample': sample, 'Bromwich_source_key': key, 'Bromwich': saved,
                                 'origin': scope['origin_Laurent_terms'][ch], 'pole_count': len(poles)})
    def transform(p):
        z = -p*p-k*k
        return 1/model.K(z)[ch]-model.contact[ch]-sum(c/z**n for n,c in origin)-sum(res/(z-root) for root,res in poles)
    values = {}
    for N, power in [(1024,32), (2048,32), (4096,32), (8192,32), (8192,40)]:
        dt = T/N
        radius = mp.exp(-mp.mpf(power)/N)
        parts = []
        for j in range(N//2+1):
            zeta = radius*mp.exp(-2j*mp.pi*j/N)
            p = (mp.mpf('1.5')-2*zeta+zeta*zeta/2)/dt
            weight = (-1)**j*(1 if j in [0,N//2] else 2)
            parts.append(weight*mp.re(transform(p)))
            if j and j % 1024 == 0:
                emit(case+'_N'+str(N)+'_r'+str(power)+'_checkpoint', {'completed_half_circle_nodes': j, 'partial_weighted_sum': text(mp.fsum(parts))})
        answer = mp.fsum(parts)*mp.exp(mp.mpf(power)/2)/(N*dt)
        values[N,power] = answer
        emit(case+'_N'+str(N)+'_r'+str(power), {'continuum': text(answer), 'CQ_minus_saved_Bromwich': enc(answer-val(saved['continuum'])),
                                             'dt': text(dt), 'radius': text(radius)})
        model.K.cache_clear()
    def extrapolate(Ns, powers):
        mat = mp.matrix([[mp.mpf(N)**(-p) for p in powers] for N in Ns])
        return mp.lu_solve(mat, mp.matrix([values[N,32] for N in Ns]))[0]
    e3 = extrapolate([2048,4096,8192], [0,2,3])
    e4 = extrapolate([1024,2048,4096,8192], [0,2,3,4])
    emit(case+'_refinement_operands', {'highest_grid_difference': text(values[8192,32]-values[4096,32]),
                                      'extraction_radius_difference': text(values[8192,40]-values[8192,32]),
                                      'extrapolated_3_levels': text(e3), 'extrapolated_4_levels': text(e4),
                                      'extrapolation_difference': text(e4-e3),
                                      'extrapolated_minus_saved_Bromwich': enc(e4-val(saved['continuum']))})
emit('coverage', {'new_selected_points': len(selected), 'previous_Bromwich_integrals_replayed': 0})
