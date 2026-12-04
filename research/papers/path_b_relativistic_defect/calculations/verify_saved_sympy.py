#!/usr/bin/env python3
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from common import *
import sympy as s
inp,out=cli();guarded();data=read(inp);rows=[]
for state in data['saved_states']:
 v={k:s.Rational(val) for k,val in state['values'].items()};E=v['E_hat'];q=v['Qp_hat']-v['Qm_hat']
 vals={'energy_sum':(E-v['I_grad']-v['I_pot']-v['I_kin']-v['I_E_full'])/E,'virial':(v['I_grad']-v['I_E_full']+3*v['I_pot']-3*v['I_kin'])/E,'charge_sum':v['Q_hat']-v['Qp_hat']-v['Qm_hat'],'Coulomb_tail':(v['I_E_tail']-v['alpha']*q*q/(8*s.pi*v['R']))/E,'Legendre_Gauss':(2*(v['I_kin']+v['I_E_full'])-v['wp']*v['Qp_hat']-v['wm']*v['Qm_hat'])/E}
 for k,val in vals.items():rows.append({'id':'saved-'+state['state']+'-'+k,'category':'paired_value','negative_control':False,'value':str(s.N(val,60))})
 if state['state']=='charged':
  corrupted=dict(v);corrupted['I_E_full']-=v['I_E_tail']
  bad=(E-corrupted['I_grad']-corrupted['I_pot']-corrupted['I_kin']-corrupted['I_E_full'])/E
  rows.append({'id':'bad-saved-dropped-Coulomb-tail','category':'mutation','negative_control':True,'value':str(s.N(bad-vals['energy_sum'],60)),'original_residual':str(s.N(vals['energy_sum'],60)),'corrupted_residual':str(s.N(bad,60))})
write(out,{'engine':'SymPy','version':s.__version__,'checks':rows,'input_sha256':sha(inp),'scope':'Raw residuals of saved stationary integrals; these report historical accuracy rather than imposing exact closure on rounded data.'})
