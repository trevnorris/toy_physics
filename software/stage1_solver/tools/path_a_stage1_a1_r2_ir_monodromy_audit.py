"""Supplement the nonzero-Einstein IR bound with explicit massless monodromy."""
import json
from fractions import Fraction as F
from pathlib import Path
import mpmath as mp
from path_a_stage1_a1_metric_kernel import populations
from path_a_stage1_a1_r2_boundary import BoundaryKernel
from path_a_stage1_a1_r2_interval_census_bank import Enclosure,iq,lo,hi,interval_text
mp.mp.dps=110;mp.iv.dps=100;iv=mp.iv;d=Path('research/pde_ledger_v3/_measurements/path_a_stage1_a1_data');outer=json.loads((d/'r2_outer.json').read_text());out={};radius=F(1,10**20);checks=[]
def emit(k,v):out[k]=v;(d/'r2_ir_monodromy_audit.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
emit('scope',{'radius_exact':str(radius),'purpose':'A stronger triangle bound explicitly includes the +1 massless logarithmic monodromy in the nonzero-Einstein small-circle comparison. The completed bank integrals and winding counts are reused, not replayed.','excluded_cases':'The A=0 small-circle construction already includes monodromy in its leading logarithmic polynomial. Positive-mass adjacent charts use their separately dominant z^(-3/2) term.'})
for reg in ['R2a','R2b2','R2b3']:
 for name,species in populations():
  boundary=BoundaryKernel(reg,species)
  if 0 not in boundary.channels:continue
  for ch,channel in enumerate(['FW','FR']):
   key=reg+'_'+name+'_'+channel;model=Enclosure(boundary,ch,F(0),outer[key+'_physical']);dominant=abs(model.constant)
   if lo(dominant)==hi(dominant)==0:continue
   physical=model.physical_bound(radius)-dominant;b=sum(boundary.channels[F(0)][ch][l]/F(2*l+1) for l in range(3));added=2*iv.pi*(1 if ch==0 else 6)*iq(radius)*abs(iq(b));full=physical+added;margin=dominant-full
   emit(key+'_operands',{'dominant_modulus':interval_text(dominant),'physical_remainder_bound':interval_text(physical),'explicit_monodromy_bound':interval_text(added),'complete_remainder_bound':interval_text(full),'strict_margin':interval_text(margin)})
   valid=lo(margin)>0;checks.append(valid);emit(key+'_assessment',{'small_disk_zero_exclusion_with_full_monodromy':valid})
emit('coverage',{'cases':len(checks),'positive_strict_margins':sum(checks),'unresolved':len(checks)-sum(checks),'winding_integrals_replayed':0})
