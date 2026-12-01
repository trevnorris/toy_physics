"""Saved-output reduction and figures, no solver replay or new model fit."""
import argparse,hashlib,json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def main():
    p=argparse.ArgumentParser();p.add_argument('--input',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();cfg=json.loads(a.input.read_text());rows=[]
    sha=lambda path:hashlib.sha256(Path(path).read_bytes()).hexdigest()
    d=json.loads(Path(cfg['derivations']).read_text())['rows'];b=json.loads(Path(cfg['binary']).read_text())['rows'];units=json.loads(Path(cfg['units']).read_text())['rows']
    def one(rr,name):return next(r for r in rr if r['test']==name)
    def emit(test,**kw):
        r={'test':test,**kw};rows.append(r);print(json.dumps(r),flush=True)
    c=one(d,'continuum_TT_nearzone');width=one(d,'source_width_and_midpoint')
    for binary in [r for r in b if r['test']=='binary_harmonics']:
        mon=binary['monopole_over_GR_per_f_bmon2'];dip=binary['dipole_over_GR_per_f_delta_charge2'];budget=cfg['positive_excess_budgets'][binary['name']]
        emit('single_channel_sensitivity',binary=binary['name'],positive_power_budget=budget,f_bmon_squared_upper=budget/mon,f_delta_charge_squared_upper=budget/dip,f_Delta_s_squared_upper_T3b=budget/(4*dip),scope='Illustrative one-channel positive-power budgets at fixed GR orbit and masses; no likelihood, cancellations, simultaneous saturation or neutron-star sensitivity inference.')
    emit('audit_totals',**{k:v for k,v in one(units,'audit_totals').items() if k!='test'})
    emit('plot_inputs',continuum_exponent=c['continuum_exponent'],saved_exponent=c['saved_exponent'],point_T1_ratios=width['point_channel_ratios'],finite_T1_ratios=width['finite_channel_ratios'])
    # Plot only quantities already computed by the three authorized physics/audit scripts.
    fig,ax=plt.subplots(2,2,figsize=(11,8),layout='constrained')
    rad=c['radial_values'];print(json.dumps({'test':'radial_plot_raw','values':rad}),flush=True)
    r=np.array([x['r'] for x in rad]);v=np.array([x['continuum_over_far'] for x in rad])
    ax[0,0].plot(r,v,'o-',label='Infinite-space TT, including near zone')
    saved=[x for x in rad if x['measured_over_continuum'] is not None]
    ax[0,0].plot([x['r'] for x in saved],[x['continuum_over_far']*x['measured_over_continuum'] for x in saved],'s',label='Preserved 95³ measurement')
    ax[0,0].axhline(1,color='0.6',lw=.8);ax[0,0].set(xlabel='Detector radius',ylabel='Amplitude / leading far field',title='TT: most radial offset is a continuum effect');ax[0,0].legend(fontsize=8)
    x=np.arange(2);ax[0,1].bar(x-.17,width['point_channel_ratios'][1:],.34,label='Point source');ax[0,1].bar(x+.17,width['finite_channel_ratios'][1:],.34,label='Gaussian, σω = 1.6');ax[0,1].set(xticks=x,xticklabels=['Vector |1|','Scalar 0'],ylabel='Radiated power / TT',title='T1: extra modes survive the point limit');ax[0,1].legend(fontsize=8)
    for j,name in enumerate(['B1913+16','J1738+0333']):
        data=[z for z in b if z['test']=='screened_binary_coefficients' and z['name']==name]
        for key,label in [('mono_per_f_bmon2','Monopole / (f b²)'),('dip_per_f_delta_charge2','Dipole / (f δ²)'),('quad_per_f','Universal-charge quadrupole / f')]:
            ax[1,j].semilogy([z['m_phi_frequency_over_Omega'] for z in data],[max(z[key],1e-25) for z in data],'o-',label=label,ms=3)
        ax[1,j].set_xscale('symlog',linthresh=.5);ax[1,j].set(xlabel='Scalar mass frequency / orbital Ω',ylabel='Channel power / GR power',title=name+' — Kepler sensitivity coefficients',ylim=(1e-22,1e5));ax[1,j].legend(fontsize=7)
    fig.suptitle('Part 3 Stage 2: conditional comparators, not a microscopic gravity derivation',fontsize=12)
    fig.savefig(cfg['figure'],dpi=170);plt.close(fig)
    a.output.write_text(json.dumps({'source_sha256':sha(__file__),'input_sha256':sha(a.input),'dependency_sha256':{cfg[k]:sha(cfg[k]) for k in ['derivations','binary','units']},'rows':rows,'figure':cfg['figure'],'figure_sha256':sha(cfg['figure'])},indent=2)+'\n')


if __name__=='__main__':main()
