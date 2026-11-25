"""Transported shape curvature and held-step-5 admission for the R4 continuation."""
import argparse
import gc
from pathlib import Path

import numpy as np

from mouth_cp10_field_shape import Bath, COMPONENTS
from mouth_exact_checkpoint_control import digest, read
from mouth_polar_shape_endpoint_review import wall
from mouth_r4_release_outer import analytic_forces, try_open
from mouth_r4_release_pilot import (ROOT, R4_COEFFICIENT_SHA, ReleaseModel, Snapshot,
                                    current_functional_only, verify_sources)
from mouth_r4_smooth_endpoint import promoted_bath
from mouth_whole_r4_relax import atomic_json


PILOT = ROOT/'research/pde_ledger_v3/_measurements/mouth_r4_release_pilot395.json'
PILOT_SHA = '2b91f5f2353639cd898c8323673262ce084bf575cc8117282c364cb2aea3ed3f'
DIAGNOSTIC = ROOT/'_scratch/s11c/r4_pilot5_transport_read01/diagnostic.json'
DIAGNOSTIC_SHA = '21d791158161a531e34ec69b5bde48957b29ec06a05a19f46cef1f370253c285'
H = 1e-4


def step_five():
    verify_sources()
    if digest(PILOT) != PILOT_SHA or digest(DIAGNOSTIC) != DIAGNOSTIC_SHA:
        raise ValueError('Step-5 measurement or transported probe archive changed')
    manifest = read(PILOT)
    for name, expected in manifest['source_sha256'].items():
        if digest(ROOT/name) != expected:
            raise ValueError(f'Released-shape evaluator changed: {name}')
    row = manifest['rows'][-1]
    source = manifest['accepted_states'][-1]
    path = ROOT/source['path']
    if row['outer'] != 5 or digest(path) != row['state_sha256'] or source['sha256'] != row['state_sha256']:
        raise ValueError('Invalid last accepted R4 state')
    with np.load(path, allow_pickle=False) as z:
        if (int(z['radius']) != 4 or int(z['winding']) != 1 or float(z['epsilon']) != 1e-8
                or not np.array_equal(z['x'], row['shape'])):
            raise ValueError('Wrong step-5 preparation')
        return Snapshot(z['x'], z['labels'], z['field'], z['t_axis']), row


def archived_hessian(state, row):
    diag = read(DIAGNOSTIC)
    if diag['endpoint_sha256'] != row['state_sha256'] or diag['probe_width'] != H:
        raise ValueError('Archived FD bank belongs to a different base or width')
    columns = []
    for i, axis in enumerate(np.eye(6)):
        sides = []
        for sign in (-1, 1):
            path = DIAGNOSTIC.parent/f'work{i%2}'/f'force{i}_{sign}.json'
            p = read(path)
            if (p['axis'] != i or p['sign'] != sign or p['h'] != H or p['J_lower'] <= 0
                    or p['collar_sha256'] != R4_COEFFICIENT_SHA
                    or not np.array_equal(p['q'], state.q+sign*H*axis)):
                raise ValueError(f'Wrong signed transported probe: {path}')
            sides.append(np.asarray(p['force']))
        columns.append((sides[0]-sides[1])/(2*H))
    matrix = np.column_stack(columns)
    if not np.array_equal(matrix, diag['H_trans']):
        raise ArithmeticError('Archived Hessian differs from signed forces')
    return matrix


def transported_hessian(model, state, folder):
    """F = -grad E. Each side starts from the identical accepted fields."""
    columns = []
    for i, axis in enumerate(np.eye(6)):
        sides = []
        for sign in (-1, 1):
            q = state.q+sign*H*axis
            trial, solid, cert = try_open(model, state, q)
            force = analytic_forces(model, trial, solid)
            atomic_json(folder/f'probe_{i}_{sign}.json', dict(q=q.tolist(), force=force.tolist(),
                        h=H, sign=sign, axis=i, certified_Jinv=cert['physical_global_lower']))
            sides.append(force)
            model.current_trial = None
            del trial, solid
            gc.collect()
        columns.append((sides[0]-sides[1])/(2*H))
    return np.column_stack(columns)


def newton_proposal(matrix, force, tau):
    """Positive spectral regularization in the original six q coordinates."""
    eigenvalues, vectors = np.linalg.eigh((matrix+matrix.T)/2)
    regularized = np.maximum(np.abs(eigenvalues), .25)
    unconstrained = vectors @ ((vectors.T @ force)/regularized)
    direction = unconstrained*min(1., tau/np.linalg.norm(unconstrained, np.inf))
    slope = -float(force @ direction)
    if not np.all(np.isfinite(direction)) or not slope < 0:
        raise ArithmeticError('Regularized shape proposal lacks strict descent')
    return direction, dict(eigenvalues=eigenvalues.tolist(), regularized=regularized.tolist(),
                           unconstrained=unconstrained.tolist(), slope=slope, direction=direction.tolist())


def readouts(model, trial, row):
    parts = dict(zip(COMPONENTS, map(float, promoted_bath(
        Bath(trial, model.base, model.fields, model.reference_depth), trial, model.reference_depth, np.zeros(6)))))
    error = sum(parts.values()) + row['crystal_energy'] + row['gauge_energy'] - row['total_energy']
    if not abs(error) <= 3e-9:
        raise ArithmeticError(f'Sector reconstruction differs from the native total by {error}')
    sectors = dict(**parts, order=parts['order_gradient']+parts['double_well'],
                   crystal_int=row['crystal_energy'], vortex_potential_and_side=parts['vortex_potential']+parts['vortex_side'],
                   total_closure=error)
    t = np.array([0., .15, .34, .50, .70, .85, 1.])
    sh = trial.shape
    profile = dict(t=t.tolist(), b=sh.radius(t*sh.length)[0].tolist(),
                   pole=wall(sh, trial.polar_shift, 1., t)[0].tolist(),
                   equator=wall(sh, trial.polar_shift, -.5, t)[0].tolist())
    return dict(sectors=sectors, profile=profile)


def preflight(folder):
    state, row = step_five()
    model = ReleaseModel(folder, 1e-8)
    trial, solid, cert = try_open(model, state, state.q)
    observed = model.observe(trial, solid, cert)
    force = analytic_forces(model, trial, solid)
    delta = {k: observed[k]-row[k] for k in
             ('total_energy', 'crystal_energy', 'gauge_energy', 'max_internal', 'certified_Jinv')}
    for k in ('native_residuals', 'current'):
        if observed[k].keys() != row[k].keys():
            raise ValueError(f'Incomplete frozen {k} measurements')
        delta.update({f'{k}.{s}':v-row[k][s] for s,v in observed[k].items()})
    delta.update({f'force.{i}':float(v) for i,v in enumerate(force-np.array(row['shape_force']))})
    arrays_equal = np.array_equal(model.labels,state.labels) and np.array_equal(model.fields,state.fields)
    matrix = archived_hessian(state, row)
    direction, proposal = newton_proposal(matrix, force, .10)
    result = dict(accepted_shape_steps=0, source= row['state_sha256'], pilot_sha256=PILOT_SHA,
                  diagnostic_sha256=DIAGNOSTIC_SHA, proposal_code_sha256=digest(Path(__file__)),
                  deltas=delta, identical_arrays=arrays_equal, certificate=cert, H_trans=matrix.tolist(),
                  proposal=proposal, **readouts(model, trial, observed))
    result['passed'] = bool(arrays_equal and all(x == 0 for x in delta.values())
                            and cert['cell_count'] == 28080 and cert['physical_global_lower'] > 0)
    atomic_json(folder/'audit.json', result)
    if not result['passed']:
        raise ArithmeticError(f'Step-5 invariance failed: {delta}')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('folder', type=Path)
    args = parser.parse_args()
    folder = args.folder.resolve()
    folder.mkdir(parents=True, exist_ok=False)
    with current_functional_only():
        preflight(folder)
