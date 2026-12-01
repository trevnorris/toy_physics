#!/usr/bin/env python3
"""Energy-weighted continuum transit references for the actual sharp packets.

New initial-state eigenproblem and continuum root/quadrature calculations, with
no PDE evolution. The spectral transit identity requires complete collection,
adiabatic propagation and negligible reflection; it is not an exact prediction
of the finite-window/discrete tapered evolution.
"""
import argparse
import json
from pathlib import Path
import numpy as np
from optics_diagnostics import SharpGuide, row, sha


def main():
    ap=argparse.ArgumentParser(); ap.add_argument('--input',type=Path,required=True); ap.add_argument('--output',type=Path,required=True)
    a=ap.parse_args()
    if a.output.exists(): raise SystemExit('Refusing to replay/overwrite spectral-reference output')
    spec=json.loads(a.input.read_text())
    result={'status':'running','provenance':{'role':'author-written post-baseline eigenproblem and continuum quadrature; not independent review',
            'config_sha256':sha(a.input),'source_sha256':sha(__file__),'dependency_sha256':sha(Path(__file__).with_name('optics_diagnostics.py'))},
            'weight_definition':'For each positive FFT mode, w_j proportional to |A_j|^2 omega_j^2 q_j^dagger M q_j with the archived U(center)=1 normalization. Both conjugate modes and FFT factors cancel in normalized weights.',
            'frequency_conventions':{'semidiscrete':'omega_j from generalized spatial eigenproblem',
                                     'midpoint':'Omega_j = 2 atan(omega_j dt/2)/dt, the actual temporal phase of implicit midpoint'},
            'scope':'Exact spectral-weight identity only for complete-window, lossless, adiabatic, reflection-free propagation. Quadratures use those assumptions, not a fitted tapered trajectory.',
            'cases':{}}
    def save():
        a.output.parent.mkdir(parents=True,exist_ok=True)
        tmp=a.output.with_suffix('.json.partial'); tmp.write_text(json.dumps(result,indent=2,allow_nan=True)+'\n'); tmp.replace(a.output)
    def emit(test,obj): print(json.dumps({'test':test,**obj},allow_nan=True),flush=True); save()
    emit('provenance',result['provenance'])
    for case in spec['cases']:
        path=(a.input.parent/case['uniform_output']).resolve(); prior=json.loads(path.read_text()); cfg=prior['config']
        setup=row(prior,'setup'); comparator=row(prior,'optical_comparator'); initial=next(r for r in prior['rows'] if r.get('test')=='sample')
        guide=SharpGuide(cfg); cont=guide.cont; dt=setup['dt']; packetwidth=cfg['packet_wavelengths']*cont.lam
        output={'status':'running','uniform_input':case['uniform_output'],'uniform_sha256':sha(path),'config':cfg,
                'dt':dt,'xstart':comparator['xstart'],'detector_x':comparator['detector_x'],
                'transport_distance':comparator['detector_x']-comparator['xstart'],'packet_modes':[]}
        result['cases'][case['name']]=output
        modes=output['packet_modes']
        for k in np.fft.fftfreq(cfg['Nx'],d=guide.dx)*2*np.pi:
            if k<=0 or abs(k-cont.k0)*packetwidth>5.5: continue
            om,v,d=guide.selected(k)
            amp2=np.exp(-((k-cont.k0)*packetwidth)**2)
            d.update(amplitude_abs_squared=float(amp2),energy_weight_unnormalized=float(amp2*om**2*d['mass_norm']),
                     midpoint_frequency=float(2*np.arctan(om*dt/2)/dt))
            d['continuum_transits']={}
            for geometry,delta in spec['tapers'].items():
                entry={}
                for convention,omega in [('semidiscrete',om),('midpoint',d['midpoint_frequency'])]:
                    val,err=cont.delay(omega,delta,guide.W,comparator['xstart'],comparator['detector_x'],spec['group_relative_step'])
                    val2,err2=cont.delay(omega,delta,guide.W,comparator['xstart'],comparator['detector_x'],spec['group_relative_step']/2)
                    entry[convention]={'delay':float(val2),'quadrature_error_estimate':float(err2),
                                       'coarser_group_difference_step_delay':float(val),
                                       'group_difference_step_change':float(val2-val),'coarser_quadrature_error_estimate':float(err)}
                d['continuum_transits'][geometry]=entry
            modes.append(d); emit('packet_mode',{'case':case['name'],**d})
            if not np.isfinite(om) or not np.isfinite(d['energy_weight_unnormalized']):
                output['status']='nonfinite'; save(); raise RuntimeError('Nonfinite packet diagnostic; raw output retained')
        total=sum(m['energy_weight_unnormalized'] for m in modes)
        for mode in modes: mode['normalized_energy_weight']=mode['energy_weight_unnormalized']/total
        energy=2*guide.dx/cfg['Nx']*total
        output['initial_energy_reconstruction']={'parseval_total':float(energy),'archived_total':initial['total_energy'],
                                                 'relative_difference':float((energy-initial['total_energy'])/initial['total_energy']),
                                                 'scope':'Comparison emitted without an agreement target assertion'}
        output['spectral_references']={}
        for geometry,delta in spec['tapers'].items():
            mono,monoerr=cont.delay(cont.omega,delta,guide.W,comparator['xstart'],comparator['detector_x'],spec['group_relative_step']/2)
            summary={'thin_fraction':delta,'monochromatic_carrier_delay':float(mono),'monochromatic_quadrature_error_estimate':float(monoerr)}
            for convention in ('semidiscrete','midpoint'):
                summary[convention]={
                    'energy_weighted_mean_delay':float(sum(m['normalized_energy_weight']*m['continuum_transits'][geometry][convention]['delay'] for m in modes)),
                    'weighted_quadrature_error_estimate':float(sum(m['normalized_energy_weight']*m['continuum_transits'][geometry][convention]['quadrature_error_estimate'] for m in modes)),
                    'weighted_group_step_change':float(sum(m['normalized_energy_weight']*m['continuum_transits'][geometry][convention]['group_difference_step_change'] for m in modes))}
            output['spectral_references'][geometry]=summary
        output['status']='completed'
        emit('case_completed',{'case':case['name'],'initial_energy_reconstruction':output['initial_energy_reconstruction'],
                               'spectral_references':output['spectral_references']})
        values=[entry[convention]['energy_weighted_mean_delay'] for entry in output['spectral_references'].values() for convention in ('semidiscrete','midpoint')]
        if not np.all(np.isfinite(values)):
            output['status']='nonfinite'; save(); raise RuntimeError('Nonfinite spectral reference; raw values retained')
    result['status']='completed'; save(); print(json.dumps({'test':'completed','cases':list(result['cases'])}),flush=True)


if __name__=='__main__': main()
