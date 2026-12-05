"""New complex points: full continuum mass-error bounds after beta integration."""
import json
from pathlib import Path
from fractions import Fraction as F
import mpmath as mp
from path_a_stage1_a1_metric_kernel import populations
from path_a_stage1_a1_r2_interval_census_bank import iq,lo,hi
from path_a_stage1_a1_r3_smooth_enclosed_logtail import EnclosedTower
from path_a_stage1_a1_r3_complex_mass_enclosure_power import full_H_uncertainty
mp.mp.dps=110;mp.iv.dps=100;iv=mp.iv
D=Path('research/pde_ledger_v3/_measurements/path_a_stage1_a1_data');out={};journal=(D/'r3_complex_mass_pilot_power.raw.jsonl').open('x')
def enc(v):
    pad=mp.mpf('1e-80')*(1+max(abs(lo(v)),abs(hi(v))))
    return [mp.nstr(lo(v)-pad,90),mp.nstr(hi(v)+pad,90)]
def cb(z):return {'real':enc(z.real),'imag':enc(z.imag)}
def emit(k,v):
    out[k]=v;journal.write(json.dumps({'key':k,'value':v})+'\n');journal.flush();print(json.dumps({'key':k,'value':v}),flush=True)
def checkpoint():(D/'r3_complex_mass_pilot_power.json').write_text(json.dumps(out,indent=2)+'\n')
preserved=[json.loads(line) for line in (D/'r3_complex_mass_pilot.raw.jsonl').read_text().splitlines()]
prior_input=next(r['value'] for r in preserved if r['key']=='case0_input')
source=json.loads((D/'r3_interval_serialized8192_eps0p1.json').read_text())
emit('scope',{'epsilon':'1/10','mesh':8192,'method':'Differentiate the exact beta-integrated micro resolvent before taking absolute values; integrate the positive triangular Schwinger-square density by intervals. Full original tail uncertainty retained.','role':'New point enclosures, not a new finite or global winding count. No completed root or spectral solve replayed.'})
preparations=[('Pop-S0_m0',1,30,1),('Pop-S0_m0',1,90,1),('Pop-S0_m0',1,100,12),('Pop-D_m0',0,30,1),('Pop-M',0,30,1)]
for j,(name,ch,x,y) in enumerate(preparations):
    model=EnclosedTower(source,8192,dict(populations())[name],ch);z=iv.mpc(x,y)
    if j==0:
        b=prior_input['comparison_H'];H=iv.mpc(*[iv.mpf([iq(F(b[c][0])).a,iq(F(b[c][1])).b]) for c in ['real','imag']]);emit('reused_case0',{'source':'r3_complex_mass_pilot.raw.jsonl','key':'case0_input','comparison_H_recomputed':False})
    else:H=model.H(z)
    emit('case'+str(j)+'_input',{'population':name,'channel':['FW','FR'][ch],'z':[x,y],'comparison_H':cb(H),'positive_beta_polynomial':list(map(str,model.pplus)),'positive_A1':str(model.ap),'mass_squared':str(model.mass),'mass_intervals':list(map(enc,model.intervals)),'midpoint_masses':list(map(enc,model.mid))})
    for parts in [32,64,128]:
        error,raw=full_H_uncertainty(model,z,parts,True)
        rows=[{**r,'derivative_bound':enc(r['derivative_bound']),'mass_displacement':enc(r['mass_displacement']),'contribution_to_K_error':enc(r['contribution_to_K_error'])} for r in raw['mode_bounds']]
        raw={k:(str(v) if k=='local_coefficient' else v if k=='Euclidean_scale' else enc(v)) for k,v in raw.items() if k!='mode_bounds'}
        emit('case'+str(j)+'_parts'+str(parts)+'_raw',{'components':raw,'mode_bounds':rows,'full_H_error':enc(error),'comparison_modulus':enc(abs(H)),'strict_point_margin':enc(abs(H)-error)})
        emit('case'+str(j)+'_parts'+str(parts)+'_assessment',{'point_zero_excluded_by_full_continuum_bound':lo(abs(H))>hi(error)})
        checkpoint()
emit('coverage',{'new_complex_points':len(preparations),'triangular_interval_orders':[32,64,128],'new_winding_counts':0,'global_census_complete':False,'independent_point_verification_complete':False});checkpoint();journal.close()
