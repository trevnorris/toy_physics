import json
from pathlib import Path
import mpmath as mp
from path_a_stage1_a1_r2_response_derivative import Response
from path_a_stage1_a1_metric_kernel import populations
mp.mp.dps=80
d=Path('research/pde_ledger_v3/_measurements/path_a_stage1_a1_data');saved=json.loads((d/'dispersion_static_r2a_pop00.json').read_text());model=Response('R2a',dict(populations())['Pop-S0_m0'],json.loads((d/'r2_outer.json').read_text()),'Pop-S0_m0');out={}
def val(o):return mp.mpc(o['real'],o['imag'])
def enc(x):return {'real':mp.nstr(mp.re(x),70),'imag':mp.nstr(mp.im(x),70)}
for key,row in saved.items():
 if not key.endswith('derivative1'):continue
 z=val(row['z']);ch=0 if '_FW_' in key else 1;direct=-model.derivative(z)[ch]/model.K(z)[ch]**2;integral=val(row['continuum_integral']);poles=val(row['pole_terms']);out[key]={'saved_integral':row['continuum_integral'],'saved_poles':row['pole_terms'],'analytic_derivative':enc(direct),'closure_difference':enc(integral+poles-direct),'old_direct_derivative':row['direct_G_or_derivative']};(d/'dispersion_derivative_recheck.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':key,'value':out[key]}),flush=True)
