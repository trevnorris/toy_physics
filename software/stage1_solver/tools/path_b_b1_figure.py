#!/usr/bin/env python3
"""Render the B1 summary figure; follow continuation order through multivalued folds."""
import argparse,json,resource
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--input',required=True,type=Path);ap.add_argument('--output',required=True,type=Path);ar=ap.parse_args();cfg=json.loads(ar.input.read_text())
    summary=json.loads(Path(cfg['summary_source']).read_text())
    data={name:json.loads(Path('_scratch/path_b_b1/'+name+'.json').read_text()) for name in cfg['data_names']}
    rowsets=summary['branches'];spec=summary['spectra'];turns=summary['turns']
    neutral=data['seed']['rows'][0];charged=data['charged_up']['rows'][0]
    # Compact scientific figure. No stylized/generated bitmap is involved.
    plt.rcParams.update({'font.size':10,'axes.grid':True,'grid.alpha':.2})
    fig,axs=plt.subplots(3,3,figsize=(17,14),constrained_layout=True)
    colors=['#2563a6','#d56825']
    for color,eta,label in zip(colors,[1,2],['primary','secondary']):
        n=sorted(rowsets['neutral_'+label],key=lambda x:x['wp']);axs[0,0].semilogy([x['wp'] for x in n],[x['Q_hat'] for x in n],'.-',color=color,label=f'eta={eta}')
        c=rowsets['charged_'+label]
        upper=sorted([x for x in c if x['source'].endswith('_up')],key=lambda x:x['wp'],reverse=True)
        core=[x for x in c if x['source'].endswith('_core')]
        returned=[x for x in c if x['source'].endswith('_arc')]
        curve=upper+core+returned
        axs[0,1].semilogy([x['wp'] for x in curve],[x['Q_hat'] for x in curve],'.-',markersize=3,color=color,label=f'eta={eta}')
    axs[0,0].set(title='Neutral localized families',xlabel='w',ylabel='Qhat');axs[0,0].legend()
    axs[0,1].set(title='Charged family folds (alpha=0.010)',xlabel='w+',ylabel='Qhat');axs[0,1].legend()
    at=[x for x in data['alpha_turn']['rows'] if not x['status'] and x['fp0']<2.5];axs[0,2].plot([x['fp0'] for x in at],[x['alpha'] for x in at],'.-')
    atmax=turns['primary_alpha_maximum']['state'];axs[0,2].plot(atmax['fp0'],atmax['alpha'],'o',color='#b51b35',label='refined maximum');axs[0,2].set(title='Coupling continuation at w+=0.75',xlabel='f+(0)',ylabel='alpha');axs[0,2].legend()
    for row,style,label in [(neutral,'--','neutral'),(charged,'-','charged')]:
        rr=np.array(row['r']);yy=np.array(row['y']);axs[1,0].plot(rr,yy[0],style,label='u '+label);axs[1,0].plot(rr,np.sqrt(yy[2]**2+yy[4]**2),style,label='f '+label)
    axs[1,0].set(xlim=(0,12),title='Stationary scalar cavity at w=0.75',xlabel='r',ylabel='dimensionless field');axs[1,0].legend(fontsize=8)
    for kind,color in [('neutral',colors[0]),('charged',colors[1])]:
        entries=[x for x in spec if x['eta']==1 and x['kind']==kind and x['N']==256 and x['R']==70 and .85<=x['w']<=1 and 'arc' not in x['source']['source']];entries.sort(key=lambda x:x['w']);ch='symmetric' if kind=='neutral' else 'breathing'
        axs[1,1].plot([x['w'] for x in entries],[x['channels'][ch]['minimum_nonzero_Omega2'] for x in entries],'.-',color=color,label=kind)
    axs[1,1].axhline(0,color='black',lw=.8);axs[1,1].set(title='Lowest breathing squared frequency',xlabel='w',ylabel='Omega squared');axs[1,1].legend()
    mix=[0]+[x['f_EM'] for x in data['partial']['rows']]+[charged['f_EM']];axs[1,2].bar(['neutral','ratio .85','ratio .60','ratio .35','charged'],mix,color='#427f91');axs[1,2].set(title='Continuous charge-family samples',ylabel='electric energy / total energy');axs[1,2].tick_params(axis='x',rotation=25)
    for name,color,label in [('pde_neutral_refined',colors[0],'neutral'),('pde_charged_refined',colors[1],'charged')]:
        arr=np.array(data[name]['samples']);axs[2,0].plot(arr[:,0],(arr[:,1]-np.mean(arr[:,1]))*1000,color=color,label=label)
    axs[2,0].set(title='Nonlinear PDE: localized breathing',xlabel='substrate time tau',ylabel='1000 (u(0,t) - mean)');axs[2,0].legend()
    arr=np.array(data['pde_unstable_small']['samples']);axs[2,1].plot(arr[:,0],arr[:,1]-arr[0,1],label='nonlinear PDE')
    axs[2,1].set(title='Unstable neutral control, amplitude 1e-4',xlabel='substrate time tau',ylabel='u(0,t) - u(0,0)');axs[2,1].legend()
    for name,color,label in [('pde_neutral_refined',colors[0],'neutral'),('pde_charged_refined',colors[1],'charged'),('pde_unstable_small','#7b4791','unstable')]:
        arr=np.array(data[name]['samples']);axs[2,2].semilogy(arr[1:,0],np.maximum(abs(arr[1:,3]-arr[0,3])/arr[0,3],1e-17),color=color,label=label)
    axs[2,2].set(title='Conservative PDE energy drift',xlabel='substrate time tau',ylabel='absolute relative drift');axs[2,2].legend()
    fig.suptitle('Path B / Stage B1 — flat-space classical spherical results\nAuthor calculations; independent review pending',fontsize=17)
    Path(cfg['figure']).parent.mkdir(parents=True,exist_ok=True);fig.savefig(cfg['figure'],dpi=170);plt.close(fig)
    output={'base_commit':cfg['base_commit'],'figure':cfg['figure'],'curve_order':'upper-frequency samples in reverse order, core continuation order, then arclength continuation order','kernel_hwm_bytes':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024}
    ar.output.write_text(json.dumps(output,indent=2)+'\n');print(json.dumps(output),flush=True)
if __name__=='__main__':main()
