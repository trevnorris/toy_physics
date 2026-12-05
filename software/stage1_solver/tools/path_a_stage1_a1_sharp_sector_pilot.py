"""Fresh full-kernel comparison points for the annular sharp evaluator."""
import json
from pathlib import Path
from fractions import Fraction as F
import mpmath as mp
from path_a_stage1_a1_sharp_sector_kernel import SharpSector, PROOF
from path_a_stage1_a1_r2_interval_census_bank import iq, lo, hi
from path_a_stage1_a1_metric_kernel import populations
from path_a_stage1_a1_r2_boundary import beta_weights

mp.mp.dps=120
mp.iv.dps=110
iv=mp.iv
D=Path('research/pde_ledger_v3/_measurements/path_a_stage1_a1_data')
out={}
def txt(x):return mp.nstr(x,95)
def box(x):return {'real':[txt(lo(x.real)),txt(hi(x.real))], 'imag':[txt(lo(x.imag)),txt(hi(x.imag))]}
def emit(k,v):
    out[k]=v
    (D/'sharp_sector_pilot.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({'key':k,'value':v}),flush=True)
emit('proof',PROOF)
index=0
for pop,ch in [('Pop-S0_m0','FW'),('Pop-S0_m0.5','FR'),
               ('Pop-Sxi_xi1over6_m0','FR'),('Pop-D_m0.1','FR'),('Pop-PathB','FW')]:
    model=SharpSector(pop,ch,32)
    a1=sum(n*beta_weights(spin,xi)[0] for spin,xi,m,n in dict(populations())[pop])
    for x,y,sheet in [(30,180,0),(40,400,1),(50,1200,-1)]:
        z=iv.mpc(iq(x),iq(y))
        emit('case'+str(index)+'_input',{'population':pop,'channel':ch,'z':[x,y],'sheet':sheet,'order':model.order})
        enclosure,error,pieces=model.enclosure(z,sheet)
        emit('case'+str(index),{'population':pop,'channel':ch,'z':[x,y],'sheet':sheet,
             'order':model.order,'mass_squared':str(model.mass),'A1':str(a1),'b':list(map(str,model.b)),
             'beta_polynomial':list(map(str,model.poly)),'scale':model.scale,
             'local1':box(iv.mpc(model.local1)),'local0':box(iv.mpc(model.local0)),
             'reference':box(model.reference(z,sheet,True)), 'enclosure':box(enclosure),
             'full_kernel_error_upper':txt(hi(error)),
             'pieces':[{'p':p['p'],'algebraic_upper':txt(hi(p['algebraic'])),
                        'exponential_upper':txt(hi(p['exponential']))} for p in pieces]})
        index+=1
emit('coverage',{'new_points':index,'independent_comparison_complete':False,'pole_census':False})
