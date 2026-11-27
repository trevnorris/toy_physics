"""Plot recorded response measurements; does not rerun any experiment."""
import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[3]
data=json.loads((ROOT/'research/pde_ledger_v3/_measurements/force_response_experiments.json').read_text())
fig,axes=plt.subplots(1,3,figsize=(14,4.3),layout='constrained')
ax=axes[0]
rows=data['runs']['optical']['measurements']['rows']
for width in (40,80,160):
 r=[x for x in rows if x['kind']=='optical' and x['width']==width]
 # Plot separate branches; do not join across the resonance/no-mode interval.
 for select in (lambda x:x['frequency_ratio']<1,lambda x:x['frequency_ratio']>1):
  z=[x for x in r if select(x)]
  ax.plot([x['frequency_ratio'] for x in z],[x['dlog_phase_speed_dlog_width'] for x in z],'o-',label=f'width {width}' if z[0]['frequency_ratio']<1 else None,color={40:'C0',80:'C1',160:'C2'}[width])
ax.axhline(0,color='0.5',lw=1);ax.set(xscale='log',xlabel='Frequency / reference resonance',ylabel='d ln(phase speed) / d ln(width)',title='Thinning: slowing or speeding?');ax.legend(fontsize=8)
ax=axes[1]
rows=data['runs']['angular']['measurements']['rows']
for mass in (.01,1):
 r=[x for x in rows if x['kind']=='dynamic_rolls' and x['radius']==5 and x['site_inertia']==mass and x['omega']>0]
 ax.loglog([x['omega'] for x in r],[x['gradient_torque_fraction'] for x in r],'o-',label=f'site inertia {mass}')
ax.set(xlabel='Drive frequency (model units)',ylabel='Squared gradient torque / total',title='Finite-time angular response');ax.legend(fontsize=8)
ax=axes[2]
rows=data['runs']['thickness']['measurements']['rows']
for law in ('sealed','local','halfspace'):
 r=[x for x in rows if x['kind']=='thickness_translation' and x['stiffness']==0 and x['exchange_law']==law]
 ax.loglog([x['outer_length'] for x in r],[x['added_mass'] for x in r],'o-',label=law)
ax.set(xlabel='Infrared scale L = 2π / k_min',ylabel='Added mass (model units)',title='Same soft profile, different exchange');ax.legend(fontsize=8)
fig.suptitle('Conditional material tests — no production throat state evolved',fontsize=12)
out=ROOT/'software/stage1_solver/reports/figures/force_response_experiments.png';out.parent.mkdir(parents=True,exist_ok=True)
fig.savefig(out,dpi=160)
print(out)
