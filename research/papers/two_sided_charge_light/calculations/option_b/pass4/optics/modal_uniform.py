#!/usr/bin/env python3
"""Uniform-guide modal reconstruction and critical-band diagnostics.

New eigenproblems + exact implicit-midpoint spectral propagation, not a
saved-data-only reduction and not a two-dimensional PDE replay. No agreement
or physics target is a pass/fail condition. Run only through the shared guard.
"""
import argparse
import json
from pathlib import Path
import numpy as np
from optics_diagnostics import CartesianGuide, row, sha


def main():
    ap=argparse.ArgumentParser(); ap.add_argument('--input',type=Path,required=True); ap.add_argument('--output',type=Path,required=True)
    a=ap.parse_args()
    if a.output.exists(): raise SystemExit('Refusing to replay/overwrite modal output')
    spec=json.loads(a.input.read_text())
    output={'status':'running','provenance':{'role':'author-written post-baseline modal diagnostic; not independent scientific review',
            'input_sha256':sha(a.input),'source_sha256':sha(__file__),'dependency_sha256':sha(Path(__file__).with_name('optics_diagnostics.py'))},
            'method':'New uniform eigenproblems and exact Cayley/implicit-midpoint modal phase, with archived scalar comparisons retained',
            'critical_band_definition':'Transition edges only: 1e-12 < directional f < 1-1e-12 and |f - f_star| <= declared halfwidth. Pure brane and pure bulk are excluded. Sum selected positive edge energies plus U kinetic energy at nodes adjacent to any selected edge; split edge energies equally to endpoints before longitudinal region selection.',
            'scope':'Uniform translation-invariant launched normal modes cannot scatter into other branches. Global critical-band energy and spatial redistribution are distinct; no irreversible absorption is assumed.',
            'cases':{}}
    def save():
        a.output.parent.mkdir(parents=True,exist_ok=True)
        temp=a.output.with_suffix('.json.partial'); temp.write_text(json.dumps(output,indent=2,allow_nan=True)+'\n'); temp.replace(a.output)
    def emit(kind,obj): print(json.dumps({'test':kind,**obj},allow_nan=True),flush=True); save()
    emit('provenance',output['provenance'])
    for item in spec['cases']:
        prior=(a.input.parent/item['prior_output']).resolve(); old=json.loads(prior.read_text()); cfg=old['config']
        if cfg['thin_fraction'] != 0: raise ValueError('Uniform diagnostic received a taper')
        setup=row(old,'setup'); oldmode=row(old,'initial_eigenmode'); samples=[r for r in old['rows'] if r.get('test')=='sample']
        guide=CartesianGuide(cfg,item.get('phase_assignment','interval_average'))
        name=item['name']; result={'status':'running','source_result':item['prior_output'],'source_result_sha256':sha(prior),'config':cfg,
                                 'normal_fractions':{'w':guide.w.tolist(),'fx':guide.fx.tolist(),'fw':guide.fw.tolist()},'time_series':[]}
        output['cases'][name]=result
        dt=setup['dt']; k0=guide.cont.k0
        om,v,diag=guide.selected(k0,True); result['carrier_mode']=diag
        result['carrier_mode']['midpoint_frequency']=float(2*np.arctan(om*dt/2)/dt)
        result['carrier_mode']['nominal_omega']=float(guide.cont.omega)
        result['census']=guide.census(k0)
        e=1e-4; omlo,_,dlo=guide.selected(k0*(1-e)); omhi,_,dhi=guide.selected(k0*(1+e))
        result['group']={'semidiscrete':float((omhi-omlo)/(2*e*k0)),
                         'midpoint':float((2*np.arctan(omhi*dt/2)-2*np.arctan(omlo*dt/2))/(dt*2*e*k0)),
                         'archived_semidiscrete':oldmode['grid_cg'],'probes':[dlo,dhi],
                         'scope':'Derivative of the declared selected branch; branch crossings can affect a finite-difference diagnostic'}
        emit('carrier_and_census',{'case':name,'carrier_mode':result['carrier_mode'],'group':result['group'],'census':result['census']})
        n=guide.nx; nw=guide.nw; freq=np.fft.fftfreq(n,d=guide.dx)*2*np.pi
        packetwidth=cfg['packet_wavelengths']*guide.cont.lam; xstart=-cfg['start_widths']*guide.W
        coefficients=[np.zeros((n,m),complex) for m in [nw,nw,nw,nw,nw-1,nw-1]]
        phase=np.zeros(n); modal=[]
        old_by_k={r['k']:r for r in oldmode['modal_records']}
        for j,k in enumerate(freq):
            if k<=0 or abs(k-k0)*packetwidth>5.5: continue
            omj,vj,dj=guide.selected(k); u,tx,tw=guide.unpack(vj)
            amp=np.exp(-.5*((k-k0)*packetwidth)**2)*np.exp(-1j*k*(xstart+guide.L/2))
            phase[j]=2*np.arctan(omj*dt/2); phase[-j]=-phase[j]
            for arr,z in zip(coefficients,[u,-1j*omj*u,tx,-1j*omj*tx,tw,-1j*omj*tw]):
                arr[j]=amp*z; arr[-j]=np.conj(amp*z)
            dj['spectral_amplitude_abs_squared']=float(abs(amp)**2)
            dj['energy_weight_unnormalized']=float(omj**2*dj['mass_norm']*abs(amp)**2)
            dj['midpoint_frequency']=float(phase[j]/dt)
            if float(k) in old_by_k:
                dj['archived_omega2']=old_by_k[float(k)]['omega2']
                dj['omega2_difference']=dj['omega2']-dj['archived_omega2']
            modal.append(dj)
        totalweight=sum(d['energy_weight_unnormalized'] for d in modal)
        for d in modal: d['energy_weight_fraction']=d['energy_weight_unnormalized']/totalweight
        result['packet_modes']=modal
        result['packet_total_energy_from_parseval']=float(2*guide.dx/n*totalweight)
        region_masks={'left':guide.x<-guide.W,'central':abs(guide.x)<guide.W,'right':guide.x>guide.W,
                      'boundary_nodes':abs(guide.x)==guide.W}
        thresholds={'nominal':1-cfg['omega_ratio']**2,'actual_semidiscrete_carrier':1-diag['omega2']/guide.cont.omega0**2,
                    'actual_midpoint_carrier':1-(result['carrier_mode']['midpoint_frequency']/guide.cont.omega0)**2}
        masks={}; mask_meta={}
        for label,star in thresholds.items():
            for band in spec['critical_band_halfwidths']:
                key=label+'__'+str(band)
                mx=(guide.fx>1e-12)&(guide.fx<1-1e-12)&(abs(guide.fx-star)<=band)
                mw=(guide.fw>1e-12)&(guide.fw<1-1e-12)&(abs(guide.fw-star)<=band)
                nodes=mx.copy(); nodes[:-1]|=mw; nodes[1:]|=mw
                masks[key]=(mx,mw,nodes)
                mask_meta[key]={'threshold_convention':label,'f_star':float(star),'halfwidth':band,
                                'mask_rule':'1e-12 < f < 1-1e-12 and abs(f-f_star)<=halfwidth','pure_phase_excluded':True,
                                'selected_fx_indices':np.flatnonzero(mx).tolist(),'selected_fw_indices':np.flatnonzero(mw).tolist(),
                                'selected_node_indices':np.flatnonzero(nodes).tolist(),'empty':bool(not(np.any(mx) or np.any(mw)))}
        result['critical_bands']=mask_meta
        result['detector_geometry']=row(old,'optical_comparator')
        result['archived_final_sample']=samples[-1]
        result['archived_completion']=row(old,'completed')
        emit('packet_and_masks',{'case':name,'packet_modes':modal,'critical_bands':mask_meta})
        E0=None
        for oldrow in samples:
            step=int(round(oldrow['t']/dt)); evolve=np.exp(-1j*step*phase)
            fields=[np.fft.ifft(ar*evolve[:,None],axis=0).real for ar in coefficients]
            en,kinetic,ex,ew=guide.energies(*fields); E=float(en.sum())
            if E0 is None: E0=E
            regions={k:float(en[mask].sum()/E0) for k,mask in region_masks.items()}
            bandrows={}
            for key,(mx,mw,nodes) in masks.items():
                xpart=ex*mx; wpart=ew*mw
                bandnodes=kinetic*nodes+(xpart+np.roll(xpart,1,axis=0))/2
                bandnodes[:,:-1]+=wpart/2; bandnodes[:,1:]+=wpart/2
                bandrows[key]={'global_fraction':float(bandnodes.sum()/E0),
                               'selected_edge_fraction':float((xpart.sum()+wpart.sum())/E0),
                               'adjacent_U_kinetic_fraction':float(np.sum(kinetic*nodes)/E0),
                               **{region:float(bandnodes[mask].sum()/E0) for region,mask in region_masks.items()}}
            centroid=float(np.sum(guide.x*en.sum(axis=1))/E)
            record={'step':step,'t':oldrow['t'],'total_energy':E,'relative_energy_error':(E-E0)/E0,
                    'centroid':centroid,'regional_fractions':regions,'critical_band_fractions':bandrows,
                    'differences_from_archived':{'total_energy_over_archived_initial':(E-oldrow['total_energy'])/samples[0]['total_energy'],
                      'centroid':centroid-oldrow['centroid'],'left':regions['left']-oldrow['energy_left'],
                      'central':regions['central']-oldrow['energy_middle'],'right':regions['right']-oldrow['energy_right']}}
            result['time_series'].append(record); emit('modal_sample',{'case':name,**record})
            if not np.isfinite(E) or not np.all(np.isfinite([centroid,*regions.values()])):
                result['status']='nonfinite'; save(); raise RuntimeError('Nonfinite modal diagnostic; raw values retained')
        result['max_absolute_archived_differences']={key:float(max(abs(r['differences_from_archived'][key]) for r in result['time_series']))
                                                   for key in result['time_series'][0]['differences_from_archived']}
        result['critical_band_global_ranges']={key:{'min':float(min(r['critical_band_fractions'][key]['global_fraction'] for r in result['time_series'])),
                                                   'max':float(max(r['critical_band_fractions'][key]['global_fraction'] for r in result['time_series']))}
                                               for key in masks}
        result['status']='completed'; emit('case_completed',{'case':name,'max_absolute_archived_differences':result['max_absolute_archived_differences'],
                                                          'critical_band_global_ranges':result['critical_band_global_ranges']})
    output['status']='completed'; save(); print(json.dumps({'test':'completed','cases':list(output['cases'])}),flush=True)


if __name__=='__main__': main()
