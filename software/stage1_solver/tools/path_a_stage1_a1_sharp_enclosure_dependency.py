"""Measure interval dependency in the preserved and new sharp contour forms."""
import json
from fractions import Fraction as F
from pathlib import Path
import mpmath as mp
from path_a_stage1_a1_metric_kernel import populations
from path_a_stage1_a1_sharp_series import SharpSeries as Monomial
from path_a_stage1_a1_sharp_series_jet import SharpSeries as Jet
from path_a_stage1_a1_r2_interval_census_bank import iq,lo,hi
mp.mp.dps=110;mp.iv.dps=100;iv=mp.iv;d=Path('research/pde_ledger_v3/_measurements/path_a_stage1_a1_data');out={};models=[('monomial',Monomial(dict(populations())['Pop-S0_m0.01'])),('whole_kernel_Taylor',Jet(dict(populations())['Pop-S0_m0.01']))]
def emit(k,v):out[k]=v;(d/'sharp_enclosure_dependency.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
def bounds(z):return {'real':[mp.nstr(lo(z.real),85),mp.nstr(hi(z.real),85)],'imag':[mp.nstr(lo(z.imag),85),mp.nstr(hi(z.imag),85)]}
emit('scope',{'population':'Pop-S0_m0.01','equation':'The same sharp H=K2/z on the upper physical sheet. Only the interval representation changes.','segments':'Vertical segments centered on the left edges of the declared R40,R80,R160 contour family.','purpose':'Measure algebraic interval-dependency inflation independently of elapsed time; no timeout or physics target is imposed.'})
for R in [40,80,160]:
 for exponent in [0,-4,-8,-12,-16,-20,-24]:
  delta=iq(F(10)**exponent);y=iq(F(R,2));z=iv.mpc(-iq(R),iv.mpf([(y-delta).a,(y+delta).b]));row={'center':[-R,str(F(R,2))],'vertical_half_width':str(F(10)**exponent)}
  for label,model in models:
   value=model.H(z,0,0,True);row[label]={'image':bounds(value),'zero_excluded':bool(lo(value.real)>0 or hi(value.real)<0 or lo(value.imag)>0 or hi(value.imag)<0)}
  emit('R'+str(R)+'_width10power'+str(exponent),row)
