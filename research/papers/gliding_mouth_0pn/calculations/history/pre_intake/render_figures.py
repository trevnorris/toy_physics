"""Publication rendering only: select saved rows, no solver imports, fitting or evolution.
Run through reproduce.py figures (mandatory memory/swap guard).
"""
from pathlib import Path
import hashlib,json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import ScalarFormatter
P=Path(__file__).resolve().parent
D=P/'evidence/research/pde_ledger_v3/_measurements'
F=P/'figures';F.mkdir(exist_ok=True)
plt.rcParams.update({'font.family':'DejaVu Serif','font.size':10,'axes.labelsize':11,
 'legend.fontsize':8.5,'pdf.fonttype':42,'ps.fonttype':42,'axes.spines.top':False,
 'axes.spines.right':False,'figure.constrained_layout.use':True,'savefig.transparent':False})
inputs=[];outputs=[]
def read(name):
 p=D/(name+'.json');inputs.append({'path':str(p.relative_to(P)),'sha256':hashlib.sha256(p.read_bytes()).hexdigest()})
 return json.loads(p.read_text())['rows']
def save(fig,name,selection):
 p=F/(name+'.pdf');fig.savefig(p,metadata={'Creator':'gliding-mouth paper render_figures.py','CreationDate':None,'ModDate':None});plt.close(fig)
 outputs.append({'file':p.name,'sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'selection':selection})
def axis():
 fig,ax=plt.subplots(figsize=(6.6,3.7));ax.grid(alpha=.18);return fig,ax
ode=read('zero_pn_effective_ode_summary')
fig,ax=axis()
styles={(0.,'relaxed'):('C0','-','o'),(.5,'relaxed'):('C1','-','s'),(0.,'held'):('C2','-','o'),(.5,'held'):('C3','--','x')}
for (z,mode),(color,ls,marker) in styles.items():
 r=next(r for r in ode if r['test']=='asymptotic_fit' and r['phase']=='final' and r['rim_ratio']==z and r['radii_mode']==mode)
 pairs=sorted(zip(r['inverse_separations'],r['measured_acceleration_ratios']))
 ax.plot(*zip(*pairs),color=color,ls=ls,marker=marker,markersize=7 if mode=='held' and z==0 else 5,mfc='none',label=rf'$\zeta={"0" if z==0 else "1/2"}$, {mode}')
ax.axhline(1,color='.4',lw=.7);ax.set(xlabel=r'Inverse current separation $1/d$',ylabel=r'$|a_1|d^2/(G_{\mathrm{eff}}M_2)$');ax.legend(ncol=2,loc='lower left')
save(fig,'family','asymptotic_fit rows, phase=final; saved samples only; held series nearly coincide')
wave=read('zero_pn_effective_wave_summary');rows=[r for r in wave if r['test']=='wave_causal_state' and r['name']=='z05_d40_causal']
fig,ax=axis()
for i in range(2):
 for key,label,ls in [('acceleration_over_causal_retarded_benchmark','Frozen partner','-'),('acceleration_over_instantaneous_causal_mass_benchmark','Current position','--')]:
  ax.plot([r['t'] for r in rows],[r[key][i] for r in rows],color=f'C{i}',ls=ls,label=f'{label}, mouth {i+1}')
ax.axvline(40,color='.35',ls=':',lw=1);ax.axhline(1,color='.5',lw=.7);ax.set(xlabel=r'Substrate time $t$',ylabel=r'$a_{i,\mathrm{PDE}}/a_{i,\mathrm{cmp}}$');ax.legend(ncol=2,loc='upper center')
save(fig,'causal','wave_causal_state, name=z05_d40_causal; ratios read directly')
fig,ax=axis();r=next(r for r in wave if r['test']=='raw_box_sequence')
ref=next(r for r in wave if r['test']=='wave_separation_comparison' and r['rim_label']=='z05' and r['L']==384)
for i in range(2):
 ax.plot(r['L'],[v[i] for v in r['acceleration_ratios']],marker='o' if i==0 else 's',color=f'C{i}',label=f'Mouth {i+1}')
 ax.axhline(ref['open_held_static_causal_mass_acceleration_ratio'][i],color=f'C{i}',ls='--',lw=1,label=f'Open-static reference, mouth {i+1}')
ax.set(xlabel=r'Periodic box length $L$',ylabel=r'$|a_i(d_0=40)|/|a_i(d_0=80)|$');ax.set_xticks(r['L']);ax.legend(loc='upper right')
save(fig,'boxes','raw_box_sequence acceleration_ratios; L=384 wave_separation_comparison static references')
raw=read('zero_pn_effective_wave_z05_d40_causal');states=[r for r in raw if r['test']=='state']
fig,ax=axis()
for key,label,ls in [('P_body',r'$P_{\mathrm{body},x}$','-'),('P_field',r'$P_{\phi,x}$','--'),('P_total',r'$P_{\mathrm{total},x}$','-.')]:
 ax.plot([r['t'] for r in states],[r[key][0] for r in states],ls=ls,label=label)
ax.axvline(40,color='.35',ls=':',lw=1);ax.set(xlabel=r'Substrate time $t$',ylabel=r'Longitudinal momentum');ax.ticklabel_format(axis='y',style='sci',scilimits=(0,0),useMathText=True);ax.legend(loc='upper left')
save(fig,'momentum','state rows from crossing trajectory, x components of saved canonical momenta')
probe_path=P/'calculations/single_mouth_probe.json'
inputs.append({'path':str(probe_path.relative_to(P)),'sha256':hashlib.sha256(probe_path.read_bytes()).hexdigest()})
probe=json.loads(probe_path.read_text())
fig,axes=plt.subplots(1,2,figsize=(7.0,3.3))
curve=probe['analytic_curve'];freq=[r['omega'] for r in curve]
axes[0].plot(freq,[r['real_normalized'] for r in curve],color='k',lw=1,label='Outgoing analytic')
axes[1].plot(freq,[r['gamma_over_M0'] for r in curve],color='k',lw=1,label='Outgoing analytic')
for r in probe['results']:
 if not r['case'].startswith('primary'):continue
 if 'omega' not in r:
  axes[0].plot(0,r['Mf_over_open'],'s',color='C0',label='Raw plateau')
  axes[0].plot(0,r['background_accounted']['Mf_over_open'],'D',color='C1',mfc='none',markersize=7,label='Background-accounted plateau')
 else:
  axes[0].plot(r['omega'],r['Re_Mf_measured']/r['M0_open'],'o',color='C0')
  axes[1].plot(r['omega'],r['gamma_measured']/r['M0_open'],'o',color='C0')
for ax in axes:
 ax.plot([],[],'o',color='C0',label='Oscillating PDE');ax.set_xlabel(r'Frequency $\omega$');ax.grid(alpha=.18)
axes[0].legend(fontsize=8,loc='lower left');axes[1].legend(fontsize=8,loc='upper left')
axes[0].set_ylabel(r'$\mathrm{Re}\,M_f(\omega)/M_f(0)$')
axes[1].set_ylabel(r'$\gamma(\omega)/M_f(0)$')
save(fig,'impedance','Saved primary responses, raw and uniform-background-accounted plateau means, and outgoing curve; no fitted coefficient or new evolution')
manifest={'baseline_commit':'a635c83c9f8394daf071c9c007cc9ce8d3977428','renderer':'render_figures.py','renderer_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'inputs':inputs,'figures':outputs,'physics_evolutions':0,'fits':0,'backend':matplotlib.__version__,'command':'python3 reproduce.py figures','determinism':'Fixed style, fonts and data order; PDF timestamps omitted. Exact bytes depend on pinned matplotlib/font environment.'}
(F/'provenance.json').write_text(json.dumps(manifest,indent=2)+'\n')
print(json.dumps({'vector_figures':len(outputs),'physics_evolutions':0}))
