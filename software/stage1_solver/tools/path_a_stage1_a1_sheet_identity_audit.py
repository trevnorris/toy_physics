"""Expose precision-dependent mass-string lookup; verify rational continuation against cut banks."""
import json
from fractions import Fraction as F
from pathlib import Path
import mpmath as mp
from path_a_stage1_a1_metric_kernel import populations,MetricKernel
from path_a_stage1_a1_r2_boundary import BoundaryKernel
from path_a_stage1_a1_r2_sheet_kernel import SheetKernel
out={};d=Path('research/pde_ledger_v3/_measurements/path_a_stage1_a1_data')
def enc(z):return {'real':mp.nstr(mp.re(z),70),'imag':mp.nstr(mp.im(z),70)}
def emit(k,v):out[k]=v;(d/'sheet_identity_audit.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
for name in ['Pop-S0_m0','Pop-S0_m0.01','Pop-S0_m0.1','Pop-S0_m0.5']:
 mp.mp.dps=80;species=dict(populations())[name];old=MetricKernel('R2a',species);bank=BoundaryKernel('R2a',species);new=SheetKernel('R2a',species)
 for crossed in [bank.thresholds[0],F(2)]:
  mapping=bank.sheet_map(old,crossed)
  for prec in [80,110]:
   mp.mp.dps=prec;z=mp.mpc('3','.7');x=old.lorentzian(z,mapping);y=new.K(z,crossed);emit(name+'_'+str(crossed)+'_precision'+str(prec),{'saved_mapping_keys':[str(k) for k in mapping],'current_mass_string':str(old.species[0][2]),'old_minus_exact':[enc(a-b) for a,b in zip(x,y)]})
  s=mp.mpf(3);banks=bank.banks(s,crossed)
  for sign,index in [(1,0),(-1,2)]:
   vals=new.K(s+sign*1j*mp.mpf('1e-60'),crossed);emit(name+'_'+str(crossed)+'_bank'+str(sign),{'offset':'1e-60','complex_minus_exact_bank':[enc(vals[ch]-s*banks[ch][index]) for ch in range(2)]})
