"""Bounded primary R4 shape release, steps 6–15, with transported Newton proposals."""
import argparse
import gc
import hashlib
import subprocess
from pathlib import Path
from time import perf_counter

import numpy as np

import mouth_r4_transported_proposal as proposal
from mouth_exact_checkpoint_control import digest, read
from mouth_r4_eulerian_relax_labels import InfeasibleLabels
from mouth_r4_eulerian_solid import InvalidSpatialCrystal
from mouth_r4_release_outer import (SHAPE_TOL, TIGHT, observe_trial, physical_stop, relaxed_half_check,
                                    save_snapshot, settle, signed_check, try_open)
from mouth_r4_release_pilot import GeometryFailure, ROOT, ReleaseModel, current_functional_only
from mouth_whole_r4_relax import atomic_json


GATE = ROOT/'research/pde_ledger_v3/_measurements/mouth_r4_newton_release_step5.json'


def checked_gate():
    gate = read(GATE)
    if not gate['passed'] or not gate['identical_arrays'] or any(gate['deltas'].values()):
        raise ValueError('Step-5 zero-drift gate failed')
    files = [(Path(__file__).resolve(), gate['driver_sha256']),
             (Path(proposal.__file__).resolve(), gate['proposal_code_sha256']), (GATE, digest(GATE))]
    head = subprocess.check_output(['git', 'rev-parse', 'HEAD'], cwd=ROOT, text=True).strip()
    for file, expected in files:
        committed = subprocess.check_output(['git','show',f'{head}:{file.relative_to(ROOT)}'],cwd=ROOT)
        if digest(file) != expected or hashlib.sha256(committed).hexdigest() != expected:
            raise ValueError(f'Driver or gate differs from locally committed record: {file}')
    return gate, head


def adjust_cap(tau, consecutive, backtracks):
    if backtracks:
        return max(.5*tau, .01), 0
    consecutive += 1
    if consecutive == 2:
        return min(1.25*tau, .15), 0
    return tau, consecutive


def check_candidate(model, state, row, force, folder):
    """Apply the pilot's half-probe and native paired-gauge endpoint criteria."""
    if row['max_internal']>TIGHT or not row['order_sign']['passed'] or physical_stop(row):
        raise ArithmeticError('Primary candidate did not pass the tight physical endpoint checks')
    relaxed_half_check(model,state,force,folder)
    model.epsilon = 1e-10
    trial,solid,_ = try_open(model,state,state.q)
    other,secondary_force = settle(model,trial,solid,folder/'secondary',row['outer'],tight=True)
    signed_check(model,trial,solid,secondary_force,folder/'secondary')
    secondary = model.snapshot(trial)
    sha = save_snapshot(folder/'secondary_endpoint.npz',secondary,model.epsilon)
    chi,chi2 = state.fields[2],secondary.fields[2]
    dchi = float(max(abs((chi-chi2).ravel())))
    energy = {k:other[k]-row[k] for k in ('total_energy','crystal_energy','gauge_energy')}
    energy['physical_energy'] = ((other['total_energy']-other['gauge_energy'])
                                 -(row['total_energy']-row['gauge_energy']))
    currents = {k:other['current'][k]-v for k,v in row['current'].items()}
    df = secondary_force-force
    checks = dict(secondary_force=max(abs(secondary_force))<=SHAPE_TOL, gauge_force=max(abs(df))<=TIGHT,
                  secondary_internal=other['max_internal']<=TIGHT, order_and_support=dchi<=TIGHT,
                  same_front=other['sampled_melted_front']==row['sampled_melted_front'],
                  sign=other['order_sign']['passed'], energy=max(abs(energy[k]) for k in
                  ('total_energy','physical_energy','crystal_energy'))<=1e-6,
                  current=max(abs(v) for k,v in currents.items() if k!='total_axial_stress')<=TIGHT)
    checks = {k:bool(v) for k,v in checks.items()}
    result = dict(primary=row, secondary=other, secondary_shape_force=secondary_force.tolist(),
                  secondary_sha256=sha, delta_chi_max=dchi, shape_force_delta=df.tolist(),
                  support_changes=int(np.count_nonzero((chi==0)!=(chi2==0))), energy_delta=energy,
                  current_delta=currents, checks=checks, passed=all(checks.values()))
    atomic_json(folder.parent/'paired.json',result)
    if not result['passed']:
        raise ArithmeticError('Paired shape candidate failed its endpoint comparison')


def armijo(model, state, base, direction, slope, folder):
    tests = []
    for n in range(21):
        alpha = 2.**-n
        delta = alpha*direction
        try:
            trial,solid,cert = try_open(model,state,state.q+delta)
            probe = observe_trial(model,trial,solid,cert,folder)
        except (GeometryFailure, InfeasibleLabels, InvalidSpatialCrystal) as exc:
            tests.append(dict(alpha=alpha,geometric_rejection=str(exc)))
        else:
            trans = probe['total_energy']-base['total_energy']
            valid = trans < 1e-4*alpha*slope and trans < 0
            tests.append(dict(alpha=alpha,slope=slope,delta_energy_trans=trans,
                              certified_Jinv=probe['certified_Jinv'],armijo=bool(valid)))
            atomic_json(folder/'line_search.json',tests)
            stop = physical_stop(probe)
            if stop:
                atomic_json(folder/'transport_pause.json',probe)
                raise RuntimeError(f'Transported trial triggered {stop}')
            if valid:
                return trial,solid,probe,delta,n
        atomic_json(folder/'line_search.json',tests)
        model.current_trial = None
        trial = solid = None
        gc.collect()
    raise RuntimeError('Shape line search exhausted 2^-20')


def run(folder):
    gate, head = checked_gate()
    state,prior = proposal.step_five()
    if gate['source']!=prior['state_sha256'] or gate['diagnostic_sha256']!=proposal.DIAGNOSTIC_SHA:
        raise ValueError('Frozen-state admission refers to another endpoint or Hessian')
    model = ReleaseModel(folder,1e-8)
    force = np.asarray(prior['shape_force'])
    base = dict(prior, sectors=gate['sectors'], profile=gate['profile'])
    rows = [base]
    atomic_json(folder/'ledger.json',rows)
    matrix = proposal.archived_hessian(state,prior)
    if not np.array_equal(matrix,gate['H_trans']):
        raise ValueError('Admitted initial curvature differs from the signed probe bank')
    tau, consecutive, origin, backtracks = .10, 0, 5, 0
    for step in range(6,16):
        start = perf_counter()
        directory = folder/f'outer_{step:02d}'
        directory.mkdir()
        refresh = step-1-origin >= 3 or backtracks > 1
        if refresh:
            bank = directory/'curvature'
            bank.mkdir()
            matrix = proposal.transported_hessian(model,state,bank)
            origin = step-1
            atomic_json(bank/'hessian.json',dict(base=origin,state_sha256=base['state_sha256'],
                        h=proposal.H,H_trans=matrix.tolist()))
        direction, detail = proposal.newton_proposal(matrix,force,tau)
        detail.update(driver_commit=head, tau=tau, hessian_base_step=origin,
                      hessian_refreshed=refresh, source_state_sha256=base['state_sha256'])
        atomic_json(directory/'proposal.json',detail)
        trial,solid,probe,delta,backtracks = armijo(model,state,base,direction,detail['slope'],directory)
        matched,new_force = settle(model,trial,solid,directory/'internal',step,tight=step==15)
        trans = probe['total_energy']-base['total_energy']
        effective = matched['total_energy']-base['total_energy']
        if not effective < 0 or matched['total_energy']>probe['total_energy']+64*abs(np.spacing(probe['total_energy'])):
            raise ArithmeticError(f'Relaxed energy failed majorization: transported={trans}, relaxed={effective}')
        data = proposal.readouts(model,trial,matched)
        state = model.snapshot(trial)
        sha = save_snapshot(directory/'accepted.npz',state,model.epsilon)
        next_tau,consecutive = adjust_cap(tau,consecutive,backtracks)
        row = dict(**matched,**data,outer=step,shape_force=new_force.tolist(),max_shape_force=max(abs(new_force)),
                   delta_q_inf=max(abs(delta)),alpha=2.**-backtracks,backtracks=backtracks,
                   delta_energy_trans=trans,delta_energy_eff=effective,ratio=effective/trans,
                   relaxed_secant=float(delta@(force-new_force)),tau=tau,tau_next=next_tau,
                   hessian_base_step=origin,hessian_refreshed=refresh,wall_seconds=perf_counter()-start)
        row['state_sha256'] = sha
        rows.append(row)
        atomic_json(folder/'ledger.json',rows)
        model.current_trial = None
        del trial,solid
        gc.collect()
        if row['max_shape_force']<=SHAPE_TOL:
            check_candidate(model,state,row,new_force,directory)
            break
        tau,force,base = next_tau,new_force,row
    atomic_json(folder/'finished.json',dict(last_accepted=rows[-1]['outer'],accepted=len(rows)-1,
                ledger_sha256=digest(folder/'ledger.json'),reason='paired equilibrium' if
                (folder/'paired.json').exists() else 'step-15 bound'))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('folder', type=Path)
    folder = parser.parse_args().folder.resolve()
    folder.mkdir(parents=True,exist_ok=False)
    try:
        with current_functional_only():
            run(folder)
    except Exception as exc:
        checkpoint = folder/'ledger.json'
        accepted = read(checkpoint)[-1]['outer'] if checkpoint.exists() else 5
        issue = dict(type=type(exc).__name__,reason=str(exc),last_accepted=accepted)
        for key in ('witness','details','diagnostics'):
            if hasattr(exc,key):
                issue[key]=getattr(exc,key)
        atomic_json(folder/'issue.json',issue)
        raise
