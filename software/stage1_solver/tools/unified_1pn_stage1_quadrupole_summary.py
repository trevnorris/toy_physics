"""Saved-data reduction only: conserved-quadrupole radiation and limitations."""
import argparse
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np


def main():
    ap=argparse.ArgumentParser();ap.add_argument('--input',type=Path,required=True);ap.add_argument('--output',type=Path,required=True)
    a=ap.parse_args();c=json.loads(a.input.read_text());src=Path(c['measurement']);d=json.loads(src.read_text());cfg=d['config'];rows=d['rows']
    get=lambda name:next(r for r in rows if r['test']==name)
    r=get('radiation_summary');fits=get('detector_fits')['fits'];nr=len(cfg['radii']);ang=fits[nr:]
    checks=[s for s in rows if s['test']=='source_grid_check'];bd=r['boundary_diagnostics'];en=np.array(r['energy_channels'])
    frac=np.array([b['six_face_one_cell_equivalent_fraction'] for b in bd]);layer=np.array([b['outer_grid_layer_energy'] for b in bd])
    rad=[];pat=[]
    for f in fits:
        scale=cfg['G']*cfg['I0']*cfg['omega']**2/(cfg['c_gw']**4*f['r'])*np.exp(-cfg['sigma']**2*cfg['omega']**2/(2*cfg['c_gw']**2))
        mu=np.cos(f['theta']);pr=scale*(1+mu**2);cr=scale*2*abs(mu)
        row={'r':f['r'],'theta':f['theta'],'phi':f['phi'],'mu':float(mu),'fit_cycles':f['cycles'],
             'plus':f['plus_amplitude'],'cross':f['cross_amplitude'],'far_plus':float(pr),'far_cross':float(cr),
             'plus_over_far':float(f['plus_amplitude']/pr),'cross_over_far':float(f['cross_amplitude']/cr) if cr>1e-30 else None,
             'plus_over_scale':float(f['plus_amplitude']/scale),'cross_over_scale':float(f['cross_amplitude']/scale)}
        (rad if len(rad)<nr else pat).append(row)
    # Amplitude patterns are compared without fitting an overall normalization.
    w=np.array(d['solid_angle_weights']);mp=np.array([x['plus'] for x in pat]);mc=np.array([x['cross'] for x in pat]);pp=np.array([x['far_plus'] for x in pat]);pc=np.array([x['far_cross'] for x in pat])
    out={'base_commit':cfg['base_commit'],'source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
         'input_sha256':hashlib.sha256(a.input.read_bytes()).hexdigest(),'dependency_sha256':{str(src):hashlib.sha256(src.read_bytes()).hexdigest()},
         'radiation':r,'radial_comparison':rad,'angular_comparison':pat,
         'angular_amplitude_relative_L2':float(np.sqrt(np.sum(w*((mp-pp)**2+(mc-pc)**2))/np.sum(w*(pp**2+pc**2)))),
         'source_checks':{'continuity_max':max(s['continuity_abs'] for s in checks),'momentum_continuity_max':max(s['momentum_continuity_abs'] for s in checks),
                          'quadrupole_grid_error_over_I0_max':max(s['grid_quadrupole_error_over_I0'] for s in checks),
                          'monopole_abs_max':max(abs(s['grid_monopole']) for s in checks),'dipole_abs_max':max(max(abs(x) for x in s['grid_dipole']) for s in checks)},
         'boundary':{'T2_including_homogeneous_six_face_fraction':float(np.sum((frac*en)[[0,3]])/sum(en[[0,3]])),
                     'T1_including_homogeneous_six_face_fraction':float(np.sum(frac*en)/sum(en)),
                     'T2_including_homogeneous_outer_grid_fraction':float(sum(layer[[0,3]])/sum(en[[0,3]])),
                     'T1_including_homogeneous_outer_grid_fraction':float(sum(layer)/sum(en)),
                     'homogeneous_over_TT_energy':float(en[3]/en[0]),
                     'scope':'End-window density diagnostic, six faces times one dx; not integrated outward flux or a rigorous bound on all image bias. Helicity densities are nonlocal; k=0 is separately retained.'},
         'scope':'One 95^3 resolution, imposed TT, forced conserved signed perturbation. No new PDE, no self-consistent binary, no continuum extrapolation. Radial fits include finite-radius and discretization effects; no ad-hoc correction.'}
    print(json.dumps(out),flush=True);a.output.write_text(json.dumps(out,indent=2)+'\n')
    fig,ax=plt.subplots(2,3,figsize=(14,8),layout='constrained')
    ax[0,0].bar(['TT work','TT detectors'],[r['TT_work_over_quad'],r['TT_detector_over_quad']],color=['#355c9b','#329775']);ax[0,0].axhline(1,color='k',ls=':');ax[0,0].set(ylim=(.95,1.05),ylabel='Measured power / mass-quadrupole formula',title='Conserved source: absolute normalization')
    xx=np.arange(3);pw=np.array(r['T1_late_work_powers'])/r['ordinary_quadrupole_formula'];ps=np.array(r['T1_on_shell_powers'])/r['ordinary_quadrupole_formula']
    ax[0,1].bar(xx-.16,pw,.32,label='Live late work');ax[0,1].bar(xx+.16,ps,.32,label='On-shell integral');ax[0,1].set(xticks=xx,xticklabels=['|2|','|1|','0'],ylabel='Power / Einstein quadrupole power',title='T1: all five modes emit');ax[0,1].legend(fontsize=8)
    rr=np.array([x['r'] for x in rad]);ax[0,2].plot(rr,[x['plus_over_far'] for x in rad],'o-',label='+');ax[0,2].plot(rr,[x['cross_over_far'] for x in rad],'s--',label='×');ax[0,2].axhline(1,color='k',ls=':');ax[0,2].set(xlabel='Detector radius',ylabel='Amplitude / leading far-zone amplitude',title=f"Radial exponent {r['radius_amplitude_exponent']:.4f}");ax[0,2].legend()
    mus=sorted(set(x['mu'] for x in pat));plus=[np.mean([x['plus_over_scale'] for x in pat if x['mu']==mu]) for mu in mus];cross=[np.mean([x['cross_over_scale'] for x in pat if x['mu']==mu]) for mu in mus];mu=np.linspace(-1,1,200)
    ax[1,0].plot(mu,1+mu**2,'-',color='#355c9b',label='1 + cos² θ');ax[1,0].plot(mu,2*abs(mu),'--',color='#329775',label='2 |cos θ|');ax[1,0].plot(mus,plus,'o',color='#355c9b');ax[1,0].plot(mus,cross,'s',color='#329775');ax[1,0].set(xlabel='cos θ',ylabel='Amplitude / G I₀ ω² exp(−σ²ω²/2c²)/(c⁴r)',title='TT angular pattern at r=96');ax[1,0].legend(fontsize=8)
    eh=[s for s in rows if s['test']=='wave_energy'];ts=[s['t'] for s in eh]
    for ch,label in enumerate(['|2|','|1|','0','homogeneous']):ax[1,1].semilogy(ts,[max(s['energy_work_relative_by_channel'][ch],1e-18) for s in eh],label=label)
    ax[1,1].axhline(1e-8,color='k',ls=':');ax[1,1].set(xlabel='Substrate time t',ylabel='|E − W| / |W|',title='Driven discrete energy balance');ax[1,1].legend(fontsize=8)
    ax[1,2].bar(['TT','vector','scalar','T1 total'],list(frac[:3])+[out['boundary']['T1_including_homogeneous_six_face_fraction']]);ax[1,2].set(yscale='log',ylabel='Six-face energy × dx / total energy',title='End-window boundary density (not flux)')
    fig.suptitle('95³ conserved mass-quadrupole companion — imposed TT vs unconstrained T1',fontsize=14)
    fig.savefig(c['figure'],dpi=170);plt.close(fig)


if __name__=='__main__':main()
